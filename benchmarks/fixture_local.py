"""Pointwise derivatives on the registered P1/P2 and Q2 synthetic fixture grids."""
from itertools import combinations

import numpy as np

from .fixture_transfer import SIZE, SLOPE, _shape


def _weights(point, counts, method):
    """Value and physical gradient weights inside one open element."""
    counts = np.asarray(counts)
    scaled = point / SIZE * counts
    cell = np.floor(scaled)
    r = scaled - cell
    if (not np.isfinite(scaled).all() or np.any(cell < 0) or np.any(cell >= counts)
            or np.any(np.minimum(r, 1-r) <= 1e-10)):
        raise ValueError("point must be strictly inside one fixture cell")
    cell = cell.astype(int)
    if method == "P1":
        axes = np.argsort(-r)
        values = -np.diff(r[axes], prepend=1., append=0.)
        if values.min() <= 1e-10:
            raise ValueError("point on tetrahedral interface")
        gradients = -np.diff(np.vstack((np.zeros(3), np.eye(3)[axes], np.zeros(3))), axis=0)
        stride = np.cumprod(np.r_[1, counts[:2]+1])
        ids = cell @ stride + np.cumsum(np.r_[0, stride[axes]])
    elif method == "Q2":
        stride = np.cumprod(np.r_[1, 2*counts[:0:-1]+1])[::-1]
        ids = 2*cell @ stride + np.indices((3, 3, 3)).reshape(3, -1).T @ stride
        s = 2*r-1
        shape = _shape(s)
        values = np.einsum("i,j,k->ijk", *shape).ravel()
        gradients = np.empty((27, 3))
        for i, t in enumerate(s):
            factors = shape.copy()
            factors[i] = [2*t-1, -4*t, 2*t+1]
            gradients[:, i] = np.einsum("i,j,k->ijk", *factors).ravel()
    else:
        raise ValueError("expected P1 or Q2")
    return ids, values, gradients*(counts/SIZE)


def _edges(trace):
    return {tuple(sorted(pair)): v for pair, v in
            zip(trace["mid_edges"], trace["mid_displacement_m"])}


def _sample(point, counts, method, delta, trace=None):
    ids, w, grad = _weights(point, counts, method)
    theta = w @ delta[ids]
    result = dict(delta_K=theta, gradient_K_m=(delta[ids] @ grad).tolist())
    if trace is None:
        return result
    if trace.get("trilinear"):
        from .fixture_trilinear import corners, weights
        scaled = point / SIZE * counts
        theta = weights(scaled % 1) @ delta[corners(counts, ids[0])]
        result = dict(delta_K=theta)
    if not abs(theta) <= 1:
        raise ValueError("outside synthetic material table")
    u = np.asarray(trace["displacement_m"])[ids]
    if method == "P1":
        # Linear temperature and quadratic displacement share tetrahedral vertices.
        mid = trace["edge_map"] if "edge_map" in trace else _edges(trace)
        displacement = (w*(2*w-1)) @ u
        du = u.T @ ((4*w[:, None]-1)*grad)
        for i, j in combinations(range(4), 2):
            v = mid[tuple(sorted((ids[i], ids[j])))]
            displacement += 4*w[i]*w[j]*np.asarray(v)
            du += np.outer(v, 4*(w[i]*grad[j]+w[j]*grad[i]))
    else:
        displacement = w @ u
        du = u.T @ grad
    result["displacement_m"] = displacement.tolist()
    elastic = (du+du.T)/2 - 2e-5*theta*np.eye(3)
    # Fixture nu = 1/4, lambda = mu = 0.4 E(T).
    mu = 28e9*(1+SLOPE*theta)
    result["stress_Pa"] = (mu*(2*elastic+np.trace(elastic)*np.eye(3))).tolist()
    return result


def compare(points_m, method, receiver, temp, solid_grid, field, trace):
    """Keep invalid locations visible without discarding the other probes."""
    probes = []
    for point in points_m:
        xyz = np.asarray(point, float)
        if xyz.shape != (3,) or not np.isfinite(xyz).all():
            raise ValueError("expected finite xyz in m")
        row = dict(point_m=xyz.tolist())
        for label, grid, data, motion in (("thermal", receiver, temp, None),
                                          ("mechanical", solid_grid, field, trace)):
            try:
                row[label] = _sample(xyz, grid, method, data, motion)
            except ValueError as exc:
                row[label+"_unresolved"] = str(exc)
        probes.append(row)
    return probes


def path_cuts(path_m, method, counts):
    """Return fractions separating smooth pieces on this grid."""
    a, b = np.asarray(path_m, float).reshape(2, 3)
    if (not np.all(np.isfinite([a, b])) or np.any(np.minimum(a, b) < 0.)
            or np.any(np.maximum(a, b) > SIZE) or np.array_equal(a, b)):
        raise ValueError("expected distinct endpoints inside the closed fixture")
    # Cell faces have integer scaled coordinate. Tetrahedra also meet
    # where a difference of two scaled coordinates is an integer.
    axes = list(np.eye(3))
    if method == "P1":
        axes.extend(i-j for i, j in combinations(np.eye(3), 2))
    cuts = [0., 1.]
    for direction in axes:
        # A decimal endpoint on a grid plane can miss its integer by
        # a few ulps (18 mm / 20 mm * 30). Snap only for cut enumeration.
        scaled = np.array([a, b])/SIZE*counts
        coords = scaled @ direction
        tol = 8*np.finfo(float).eps*np.maximum(1., scaled @ abs(direction))
        u, v = np.where(abs(coords-np.rint(coords)) <= tol, np.rint(coords), coords)
        for face in range(int(np.floor(min(u, v)))+1, int(np.ceil(max(u, v)))):
            cuts.append((face-u)/(v-u))
    return np.unique(cuts)


def stress_path(path_m, method, counts, field, trace):
    """Integrate the unsmoothed stress over a straight undeformed segment."""
    cuts = path_cuts(path_m, method, counts)
    a, b = np.asarray(path_m, float).reshape(2, 3)
    # Q2 temperature along an oblique segment has degree <= 6.
    # Stress includes its product with the affine modulus (degree <= 12).
    # The squared Q2 stress has degree <= 24. For P1/P2 the
    # corresponding degree is <= 4, including the temperature law.
    # With a trilinear temperature, squared stress has degree <= 12.
    order = 7 if trace.get("trilinear") else 3
    x, w = np.polynomial.legendre.leggauss(13 if method == "Q2" else order)
    result = dict(endpoints_m=[a.tolist(), b.tolist()], segments=[])
    total = np.zeros((3, 3))
    moments = []
    direction = (b-a)/np.linalg.norm(b-a)
    traction_moments = []
    motion = dict(trace, displacement_m=np.asarray(trace["displacement_m"]))
    if method == "P1":
        motion["edge_map"] = _edges(trace)
    for start, end in zip(cuts, cuts[1:]):
        row = dict(start_fraction=start, end_fraction=end)
        result["segments"].append(row)
        t = start+(end-start)*(x+1)/2
        try:
            stress = [_sample(a+s*(b-a), counts, method, field, motion)["stress_Pa"] for s in t]
        except ValueError as exc:
            row["unresolved"] = str(exc)
            continue
        mean = np.einsum("i,ijk->jk", w/2, stress)
        centered = np.asarray(stress)-mean
        variance = np.einsum("i,ijk->jk", w/2, centered**2)
        # Project the full tensor before squaring so correlated components
        # and the signs of off-diagonal entries survive an oblique cut.
        traction = np.asarray(stress) @ direction
        normal = traction @ direction
        shear = traction-normal[:, None]*direction
        axial = float(w @ normal/2)
        spread = float(w @ (normal-axial)**2/2)
        tangential = float(w @ np.sum(shear**2, axis=1)/2)
        row.update(mean_normal_Pa=axial, std_normal_Pa=float(np.sqrt(spread)),
                   rms_shear_Pa=float(np.sqrt(tangential)))
        traction_moments.append((end-start, axial, spread, tangential))
        moments.append((end-start, mean, variance))
        row["mean_stress_Pa"] = mean.tolist()
        row["std_stress_Pa"] = np.sqrt(variance).tolist()
        total += (end-start)*mean
    if any("unresolved" in row for row in result["segments"]):
        result["unresolved"] = "incomplete segment coverage"
    else:
        result["mean_stress_Pa"] = total.tolist()
        axial = sum(f*p for f, p, _, _ in traction_moments)
        spread = sum(f*(v+(p-axial)**2) for f, p, v, _ in traction_moments)
        tangential = sum(f*q for f, _, _, q in traction_moments)
        result.update(mean_normal_Pa=float(axial), std_normal_Pa=float(np.sqrt(spread)),
                      rms_shear_Pa=float(np.sqrt(tangential)))
        # Add within-cell variation and jumps about the overall mean
        # without subtracting two large raw moments.
        within = sum(length*local for length, _, local in moments)
        between = sum(length*(mean-total)**2 for length, mean, _ in moments)
        result["within_variance_Pa2"] = within.tolist()
        result["between_variance_Pa2"] = between.tolist()
        variance = within+between
        result["std_stress_Pa"] = np.sqrt(variance).tolist()
        result["rms_stress_Pa"] = np.sqrt(variance+total**2).tolist()
    return result
