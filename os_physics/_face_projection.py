"""Local discontinuous P1 projection between nonmatching contact quadratures."""
import numpy as np
from scipy.spatial import cKDTree

from .overlap import TRIANGLE_RULE, _clip, _pairs, _shape


def _faces(xy, weight):
    if len(xy) % 3:
        raise ValueError("projection requires degree-two triangle triplets")
    samples = xy.reshape(-1, 3, 2)
    triangles = 2*samples-samples.mean(axis=1, keepdims=True)
    edges = triangles[:, 1:]-triangles[:, :1]
    areas = weight.reshape(-1, 3).sum(axis=1)
    # A clip on a shared edge can leave a zero-width triangle in floating point.
    keep = areas > 64*np.finfo(float).eps*areas.sum()
    if (not np.allclose(weight.reshape(-1, 3), areas[:, None]/3, atol=0, rtol=1e-10)
            or not np.allclose(abs(np.linalg.det(edges[keep]))/2, areas[keep], atol=0, rtol=1e-8)
            or areas[~keep].sum() > 1e-12*areas.sum()):
        raise ValueError("check degree-two triangle weights and geometry")
    return triangles[keep], np.linalg.inv(edges[keep]), areas[keep], keep


def project(old, source, new, target, normal, fields, mu):
    """Transfer sample values by testing against each target cardinal function."""
    origin = old[0]
    u = np.cross(normal, np.eye(3)[np.argmin(abs(normal))])
    u /= np.linalg.norm(u)
    plane = np.column_stack((u, np.cross(normal, u)))
    if np.max(abs((np.vstack((old, new))-origin) @ normal)) > 1e-10:
        raise ValueError("projection needs coplanar pairs")
    a, ia, aa, left = _faces((old-origin) @ plane, source)
    b, ib, ab, right = _faces((new-origin) @ plane, target)
    values = fields.reshape(-1, 3, fields.shape[1])[left]
    rhs = np.zeros((len(b), 3, fields.shape[1]))
    ca, cb = np.zeros_like(aa), np.zeros_like(ab)
    pieces = 0
    for i, j in _pairs(a, b):
        for area, triangle in _clip(a[i], b[j]):
            points = TRIANGLE_RULE @ triangle
            # Cardinal basis at the three Gauss points, inverse rule 2I - 11'/3.
            sa = 2*_shape(a[i], ia[i], points)-1/3
            sb = 2*_shape(b[j], ib[j], points)-1/3
            rhs[j] += (area/3)*sb.T @ (sa @ values[i])
            ca[i] += area
            cb[j] += area
            pieces += 1
    if (not np.allclose(ca, aa, atol=0, rtol=1e-8)
            or not np.allclose(cb, ab, atol=0, rtol=1e-8)):
        raise ValueError("incomplete contact triangle coverage")
    # Degree-two integration diagonalizes the element mass in this basis.
    mapped = np.empty((len(new), fields.shape[1]))
    active = np.repeat(right, 3)
    mapped[active] = rhs.reshape(-1, fields.shape[1])/target[active, None]
    if not active.all():
        mapped[~active] = fields[cKDTree(old).query(new[~active])[1]]
    # Check zeroth and first moments in a centered, dimensionless basis.
    span = np.sqrt(source.sum())
    def basis(x):
        return np.column_stack((np.ones(len(x)), (x-origin)/span))
    first = basis(old).T*source
    second = basis(new).T*target
    scale = (np.abs(first) @ np.abs(fields)).max(axis=0)
    if not np.all(np.abs(first @ fields-second @ mapped) <= 1e-8*scale):
        raise ValueError("contact projection failed moment check")
    p = mapped[:, 3]
    excess = np.linalg.norm(mapped[:, 4:], axis=1)-mu*np.maximum(0., p)
    return mapped, dict(intersection_pieces=pieces,
                        source_skipped_m2=float(source[~np.repeat(left, 3)].sum()),
                        target_nearest_m2=float(target[~active].sum()),
                        tension_Pa=float(max(0., -min(p))),
                        shear_excess_Pa=float(max(0., max(excess))))


def constrain(x, area, normal, mapped, mu, kt):
    """Area-weighted least change subject to pair force, moment and Coulomb cones."""
    from scipy.optimize import least_squares
    if not (0 <= mu < np.inf and 0 < kt < np.inf):
        raise ValueError("need nonnegative friction and positive tangential stiffness")
    weights = area/area.sum()
    r = (x-weights @ x)/np.sqrt(area.sum())
    traction = mapped[:, 3:4]*normal+mapped[:, 4:]
    scale = np.max(np.linalg.norm(traction, axis=1))
    if not scale:
        return dict(evaluations=0, peak_correction_Pa=0., shear_correction_J=0.)
    seed = traction/scale
    # A compressive resultant must act in the convex hull of target samples.
    # This cheap necessary condition can certify some infeasible coarsenings.
    p = weights*mapped[:, 3]/scale
    if p.sum() > 0:
        center = (p @ r)/p.sum()
        if np.any(center < r.min(axis=0)-1e-10) or np.any(center > r.max(axis=0)+1e-10):
            raise ValueError("pressure center outside target sample bounds, refine the target patch")

    def project_cone(dual):
        trial = seed+dual[:3]+np.cross(dual[3:], r)
        p = trial @ normal
        tangent = trial-p[:, None]*normal
        s = np.linalg.norm(tangent, axis=1)
        # Outside the cone, project onto the ray (1, mu) or its apex.
        q = np.where(s <= mu*p, p, np.maximum(0., (p+mu*s)/(1+mu**2)))
        factor = np.divide(mu*q, s, out=np.zeros_like(s), where=s > 0)
        return q, tangent*np.minimum(1., factor)[:, None]

    def residual(dual):
        p, t = project_cone(dual)
        delta = p[:, None]*normal+t-seed
        return np.r_[weights @ delta, weights @ np.cross(r, delta)]

    # A zero of the six dual equations satisfies stationarity and balance.
    result = least_squares(residual, np.zeros(6), gtol=1e-14, max_nfev=200)
    if np.linalg.norm(result.fun) > 1e-10:
        raise ValueError("unresolved Coulomb force and moment constraints, refine the target patch")
    p, t = project_cone(result.x)
    change = scale*(p[:, None]*normal+t)-traction
    energy = area @ ((scale*t)**2-mapped[:, 4:]**2).sum(axis=1)/(2*kt)
    # Preserve the projected tangential motion anchor - shear/kt.
    mapped[:, :3] += (scale*t-mapped[:, 4:])/kt
    mapped[:, 3] = scale*p
    mapped[:, 4:] = scale*t
    return dict(evaluations=result.nfev, shear_correction_J=float(energy),
                peak_correction_Pa=float(np.linalg.norm(change, axis=1).max()))
