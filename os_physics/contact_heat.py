"""Integrate a prescribed affine unilateral pressure field on P1 faces."""
import numpy as np
from scipy.sparse import coo_matrix

from ._stops import _rule


def _positive(values):
    vertices = np.eye(3)
    polygon = []
    for i, value in enumerate(values):
        prev = values[i-1]
        if (value > 0) != (prev > 0):
            fraction = prev/(prev-value)
            polygon.append(vertices[i-1]*(1-fraction)+vertices[i]*fraction)
        if value > 0:
            polygon.append(vertices[i])
    for i in range(2, len(polygon)):
        yield np.array([polygon[0], polygon[i-1], polygon[i]])


def _inputs(nodes_m, faces, signed_Pa, slope_W_m2K_Pa, background_W_m2K):
    x = np.asarray(nodes_m, float)
    p = np.asarray(signed_Pa, float)
    ids = np.asarray(faces)
    if (x.ndim != 2 or x.shape[1] != 3 or p.shape != (len(x),)
            or not np.isfinite(x).all() or not np.isfinite(p).all()):
        raise ValueError("use finite xyz and one signed pressure per node")
    if (ids.ndim != 2 or ids.shape[1] != 3 or not len(ids) or ids.dtype.kind not in "iu"
            or ids.min() < 0 or ids.max() >= len(x)
            or len(np.unique(np.sort(ids, axis=1), axis=0)) != len(ids)):
        raise ValueError("use distinct triangular faces with valid node indices")
    if any(type(v) not in (float, int) or not np.isfinite(v) or v < 0
           for v in (slope_W_m2K_Pa, background_W_m2K)):
        raise ValueError("use nonnegative finite contact slope and background")
    a, b, c = x[ids].transpose(1, 0, 2)
    area = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
    if np.any(area <= 0):
        raise ValueError("degenerate contact triangle")
    return ids, p, area


def _assemble(blocks, ids, size):
    return coo_matrix((blocks.ravel(), (np.repeat(ids, 3), np.tile(ids, (1, 3)).ravel())),
                      shape=(size, size)).tocsr()


def operator(nodes_m, faces, signed_Pa, slope_W_m2K_Pa, background_W_m2K=0.):
    """Return CSR B in W/K. Nodal outward power is B @ (T - bath_K)."""
    ids, p, area = _inputs(nodes_m, faces, signed_Pa, slope_W_m2K_Pa, background_W_m2K)
    blocks = background_W_m2K*area[:, None, None]*(np.eye(3)+1)/12
    for block, values, scale in zip(blocks, p[ids], area):
        for triangle in _positive(values):
            # Barycentric determinant is the subtriangle area fraction.
            weight = scale*abs(np.linalg.det(triangle))*slope_W_m2K_Pa
            for local, w in _rule():
                N = local @ triangle
                block += weight*w*max(0., N @ values)*np.outer(N, N)
    return _assemble(blocks, ids, len(p))


def interval(nodes_m, faces, start_Pa, end_Pa, slope_W_m2K_Pa, background_W_m2K=0., *, order=4):
    """Mean nodal power = B0 @ gap0_K + B1 @ gap1_K, gaps relative to bath.

    Return two CSR matrices (W/K) for affine-in-time signed pressure and
    temperature difference on fixed P1 triangles. Split at changes of
    vertex sign, then apply Gauss integration on each time segment.
    """
    ids, p, area = _inputs(nodes_m, faces, start_Pa, slope_W_m2K_Pa, background_W_m2K)
    q = np.asarray(end_Pa, float)
    if q.shape != p.shape or not np.isfinite(q).all():
        raise ValueError("use one finite final signed pressure per node")
    if type(order) is not int or order < 1:
        raise ValueError("positive integer time quadrature order required")
    points, weights = np.polynomial.legendre.leggauss(order)
    rule, spatial = map(np.array, zip(*_rule()))
    first = background_W_m2K*area[:, None, None]*(np.eye(3)+1)/24
    last = first.copy()
    for i, face in enumerate(ids):
        a, b = p[face], q[face]
        crossing = ((a < 0) & (b > 0)) | ((a > 0) & (b < 0))
        times = np.unique(np.r_[0., a[crossing]/(a[crossing]-b[crossing]), 1.])
        for left, right in zip(times, times[1:]):
            half = (right-left)/2
            for t, w in zip(left+half*(1+points), weights):
                values = (1-t)*a+t*b
                for tri in _positive(values):
                    N = rule @ tri
                    scale = half*w*area[i]*slope_W_m2K_Pa*abs(np.linalg.det(tri))
                    mass = scale*(N.T*(spatial*np.maximum(0., N @ values))) @ N
                    first[i] += (1-t)*mass
                    last[i] += t*mass
    return _assemble(first, ids, len(p)), _assemble(last, ids, len(p))


def front(nodes_m, stop, displacement_m, temperature_K, bath_K, slope_W_m2K_Pa,
          background_W_m2K=0.):
    """Reintegrate one unilateral P1 stop on reference faces, clipping at zero gap."""
    x = np.asarray(nodes_m, float)
    u = np.asarray(displacement_m, float)
    temp = np.asarray(temperature_K, float)
    n = np.asarray(stop["normal"], float)
    k, gap = stop["stiffness_N_m3"], stop["gap_m"]
    if (u.shape != x.shape or x.ndim != 2 or x.shape[1] != 3 or temp.shape != (len(x),)
            or n.shape != (3,) or not 0 < np.linalg.norm(n) < np.inf
            or not np.isfinite(u).all() or not np.isfinite(temp).all()
            or any(type(v) not in (int, float) or not np.isfinite(v) for v in (k, gap, bath_K))
            or k <= 0 or gap < 0):
        raise ValueError("check P1 displacements, temperatures, normal, stiffness and gap")
    n = n/np.linalg.norm(n)
    travel = u @ n-gap
    faces = np.asarray(stop["faces"])
    B = operator(x, faces, k*travel, slope_W_m2K_Pa, background_W_m2K)
    # The pressure-weighted mass matrix vanishes outside contact, so
    # signed travel can be used directly in the stored energy integral.
    P = operator(x, faces, k*travel, 1.)
    load = -np.asarray(P.sum(axis=1))*n
    area = 0.
    for face in faces:
        a, b, c = x[face]
        full = np.linalg.norm(np.cross(b-a, c-a))/2
        area += full*sum(abs(np.linalg.det(t)) for t in _positive(travel[face]))
    return dict(active_area_m2=float(area), compression_N=float(P.sum()),
                force_N=load.sum(axis=0).tolist(), moment_Nm=np.cross(x, load).sum(axis=0).tolist(),
                energy_J=float(.5*(P @ travel).sum()), conductance_W_K=float(B.sum()),
                heat_W=float((B @ (temp-bath_K)).sum()))


def positivity(left_J_K, right_J_K):
    """Sufficient discrete sign test for L u_new = R u_old + heat.

    Require L to have nonpositive off-diagonals and strictly positive
    row sums, and R to be entrywise nonnegative. For nonnegative heat
    and initial rises this implies a nonnegative solution in exact
    arithmetic. Report violations, retaining the sign of the least row sum.
    """
    import math
    from scipy.sparse import csr_matrix

    left = csr_matrix(left_J_K, copy=True)
    right = csr_matrix(right_J_K, copy=True)
    if left.dtype.kind not in "fiu" or right.dtype.kind not in "fiu":
        raise ValueError("real thermal matrices required")
    left, right = left.astype(float), right.astype(float)
    left.sum_duplicates()
    right.sum_duplicates()
    if (not left.shape[0] or left.shape[0] != left.shape[1] or left.shape != right.shape
            or not np.isfinite(left.data).all() or not np.isfinite(right.data).all()):
        raise ValueError("matching finite nonempty square thermal operators required")
    minimum = min(math.fsum(left.data[i:j]) for i, j in zip(left.indptr, left.indptr[1:]))
    left.setdiag(0.)
    excess = float(np.max(left.data, initial=0.))
    deficit = max(0., float(-np.min(right.data, initial=0.)))
    return dict(sufficient=minimum > 0 and excess == 0 and deficit == 0,
                min_row_sum_J_K=minimum, offdiagonal_excess_J_K=excess,
                negative_entry_magnitude_J_K=deficit)


def axial_conduction(nodes_m, cells, conductivity_W_mK):
    """Isotropic P1 conduction on tetrahedra with three axial edges.

    Return CSR in W/K. Use edge differences to retain exact structural
    zeros, including on graded cuboid grids. No geometric tolerance.
    """
    from . import _sparse

    x = np.asarray(nodes_m, float)
    c = np.asarray(cells)
    k = conductivity_W_mK
    if (x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all()
            or c.ndim != 2 or c.shape[1] != 4 or not len(c) or c.dtype.kind not in "iu"
            or c.min() < 0 or c.max() >= len(x) or not 0 < k < np.inf):
        raise ValueError("finite xyz, valid tetrahedra and positive conductivity required")
    a, b = np.triu_indices(4, 1)
    delta = abs(x[c[:, a]]-x[c[:, b]])
    axial = (delta != 0).sum(axis=2) == 1
    if not np.all(((delta != 0) & axial[:, :, None]).sum(axis=1) == 1):
        raise ValueError("one edge parallel to each coordinate axis required")
    row, edge = np.nonzero(axial)
    pairs = np.column_stack([c[row, a[edge]], c[row, b[edge]]])
    length = delta[row, edge].sum(axis=1).reshape(-1, 3)
    volume = np.prod(length, axis=1)/6
    weights = k*volume[:, None]/length**2
    if not np.isfinite(weights).all() or np.any(weights <= 0):
        raise ValueError("invalid edge conductance")
    return _sparse.matrix(pairs, weights.reshape(-1, 1, 1)*np.array([[1., -1.], [-1., 1.]]), len(x))


def lumped_substeps(capacity_J_K, conduction_diagonal_W_K, bath_peak_W_K, duration_s, theta):
    """Plan equal substeps for the old-temperature diagonal in a lumped bath.

    Supply a pointwise upper bound on each node's exchange conductance.
    The old endpoint basis integrates to half the step. Assumes a diagonal
    capacity and a fixed conduction matrix. Check the assembled signs too.
    """
    import math

    cap, h, g = (np.asarray(a, float) for a in
                 (capacity_J_K, conduction_diagonal_W_K, bath_peak_W_K))
    if (cap.ndim != 1 or not cap.size or h.shape != cap.shape or g.shape != cap.shape
            or not all(np.isfinite(a).all() for a in (cap, h, g)) or np.any(cap <= 0)
            or np.any(h < 0) or np.any(g < 0) or not 0 < duration_s < math.inf or not 0 <= theta <= 1):
        raise ValueError("positive capacities and duration, nonnegative rates and theta in [0,1]")
    rates = ((1-theta)*h+.5*g)/cap
    node = int(np.argmax(rates))
    rate = float(rates[node])
    count = max(1, math.ceil(duration_s*rate))
    return dict(substeps=count, limiting_node=node if rate else None,
                max_rate_s_inv=rate, step_s=float(duration_s/count))


def relocation_profile(loads_J, weights_K_J, *, maximize, positions_m=None, support=None):
    """Exposure extrema at every global heat relocation budget breakpoint.

    Supply nonnegative (bin, node) energies and (bin, substep, node)
    adjoint coefficients. Time placement in the bin is free. Relocation
    within that bin costs the amount of energy moved. With distinct
    planar positions, charge joules times Euclidean displacement
    instead. Divide cost by total energy to give a mean distance.
    A boolean support mask matching sensitivities can restrict allowed
    substeps and nodes. Positive origins need an admissible time.
    """
    q, z = np.asarray(loads_J, float), np.asarray(weights_K_J, float)
    if (q.ndim != 2 or z.ndim != 3 or z.shape[::2] != q.shape or not z.size
            or not np.isfinite(q).all() or not np.isfinite(z).all()
            or np.any(q < 0.) or type(maximize) is not bool):
        raise ValueError("matching bin energies, substep sensitivities and boolean direction required")
    direction = 1. if maximize else -1.
    if support is None:
        best = np.max(direction*z, axis=1)
    else:
        mask = np.asarray(support)
        if mask.dtype.kind != "b" or mask.shape != z.shape:
            raise ValueError("one boolean support flag per sensitivity required")
        if np.any((q > 0) & ~mask.any(axis=1)):
            raise ValueError("positive input has no supported substep")
        # A disabled destination with zero input can never improve any
        # feasible origin. Assign a dominated value to keep products finite.
        signed = direction*z
        floor = signed.min(axis=(1, 2), keepdims=True)
        best = np.max(np.where(mask, signed, floor), axis=1)
    initial = float(np.sum(q*best))
    if positions_m is not None:
        return _distance_profile(q, best, initial, direction, positions_m)
    gain = best.max(axis=1, keepdims=True)-best
    useful = (q > 0) & (gain > 0)
    order = np.argsort(-gain[useful])
    mass = q[useful][order]
    slope = gain[useful][order]
    total = float(q.sum())
    fraction = np.cumsum(mass)/total if len(mass) else np.array([])
    value = initial+np.cumsum(mass*slope)
    return dict(total_J=total, fraction=np.r_[0., np.minimum(fraction, 1.), 1.].tolist(),
                exposure_K=(direction*np.r_[initial, value, value[-1] if len(mass) else initial]).tolist())


def _distance_profile(q, best, initial, direction, positions_m):
    x = np.asarray(positions_m, float)
    if (x.shape != (q.shape[1], 2) or not np.isfinite(x).all()
            or len(np.unique(x, axis=0)) != len(x)):
        raise ValueError("distinct finite planar coordinates per node required")
    pieces = []
    for node in np.flatnonzero(q.max(axis=0)):
        distances = np.hypot(*(x-x[node]).T)
        radii, ids = np.unique(distances, return_inverse=True)
        for i in np.flatnonzero(q[:, node]):
            # Equal costs retain only the largest achievable objective.
            z = np.full(len(radii), -np.inf)
            np.maximum.at(z, ids, best[i])
            # Upper concave envelope up to the first maximum.
            hull = [0]
            for j in range(1, len(radii)):
                if z[j] <= z[hull[-1]]:
                    continue
                while len(hull) >= 2:
                    a, b = hull[-2:]
                    if (z[b]-z[a])*(radii[j]-radii[b]) > (z[j]-z[b])*(radii[b]-radii[a]):
                        break
                    hull.pop()
                hull.append(j)
            for a, b in zip(hull, hull[1:]):
                cost = radii[b]-radii[a]
                gain = z[b]-z[a]
                pieces.append((gain/cost, q[i, node]*cost, q[i, node]*gain))
    # Marginal gains decrease within each origin. Sorting globally thus
    # respects the local order, including partial use of one segment.
    pieces.sort(key=lambda p: p[0], reverse=True)
    total = float(q.sum())
    cost = np.cumsum([p[1] for p in pieces])
    value = initial+np.cumsum([p[2] for p in pieces])
    return dict(total_J=total, mean_distance_m=(np.r_[0., cost]/total if total else np.zeros(1)).tolist(),
                exposure_K=(direction*np.r_[initial, value]).tolist())
