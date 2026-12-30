"""Signed heat from the fixture's moving P2 contact and affine P1 temperature."""
from math import lcm

import numpy as np

from .fixture_pressure import _controls, _children
from .fixture_transfer import SIZE, basis


def _weighted(a, b, c, start, end):
    """Integral of [a+b*s+c*s²]+ [start+(end-start)*s]+ from zero to one."""
    slope = end-start
    cut = np.divide(-start, slope, out=np.zeros_like(start), where=slope != 0).clip(0, 1)
    left = np.where(start > 0, 0., cut)
    right = np.where(end > 0, 1., cut)
    d = b*b-4*a*c
    q = -.5*(b+np.copysign(np.sqrt(d.clip(min=0)), b))
    r = np.divide(q, c, out=np.zeros_like(q), where=(d >= 0) & (c != 0))
    t = np.divide(a, q, out=np.zeros_like(q), where=(d >= 0) & (q != 0))
    low = np.clip(np.minimum(r, t), left, right)
    high = np.clip(np.maximum(r, t), left, right)
    total = 0.
    for l, h in ((left, low), (low, high), (high, right)):
        x, width = (l+h)*.5, h-l
        y = start+slope*x
        # The cubic product has no odd moments about the midpoint.
        area = y*(a+x*(b+c*x))+width**2/12*(y*c+slope*(b+2*c*x))
        total += width*area.clip(min=0)
    return total


def _refine(grid, n):
    """Evaluate a nested P2 grid on the same triangular diagonals."""
    p = (len(grid)-1)//2
    if p == n:
        return grid
    x, y = np.meshgrid(np.arange(2*n+1), np.arange(4*n+1), indexing="ij")
    ratio = 2*(n//p)
    i, j = np.minimum(x//ratio, p-1), np.minimum(y//ratio, 2*p-1)
    u, v = x/ratio-i, y/ratio-j
    w = np.stack([1-np.maximum(u, v), np.minimum(u, v), abs(u-v)], axis=2)
    matrices = _controls(grid).reshape(2, p, 2*p, 3, 3)
    return np.einsum("...i,...ij,...j->...", w, matrices[(v > u).astype(int), i, j], w)


def _limits(blocks, temperature, distance=None):
    # Average of triangle Bernstein degree-2 basis ij times P1 shape k
    # is (1 + [i=k] + [j=k])/30. Each column sums to 1/3.
    i, j = np.triu_indices(3)
    weights = (1+np.eye(3)[i]+np.eye(3)[j])/30
    values = blocks[:, :, i, j]
    if distance is None:
        mean, mass = values @ (3*weights), 1/3
    else:
        # Multiply by each barycentric coordinate l before applying Jensen.
        # The degree-three contribution gains a factor (1+n_l)/6.
        gain = (30*weights[:, None, :]+np.eye(3)[None])/6
        weights = np.einsum("ikl,nl->nik", weights[..., None]*gain, distance)
        mass = weights.sum(axis=1)
        mean = np.einsum("qni,nik->qnk", values, weights)/mass
    def flow(sign):
        start, end = sign*temperature
        low = (_weighted(*mean, start, end)*mass).sum(axis=1)
        high = (_weighted(*values[..., None], start[:, None], end[:, None])*weights).sum(axis=(1, 2))
        return low, high
    lower, upper = flow(1)
    inward_low, inward_high = flow(-1)
    return np.array([lower-inward_high, upper-inward_low])


def heat(start_nm, end_nm, rate_nm_s, start_K, end_K, counts, dt, depth, *, moments=False, local=False):
    """Shoe heat in J over one step. Temperature inputs are excess above shoe bath."""
    data = np.asarray([start_nm, end_nm, rate_nm_s], float)
    p = (data.shape[1]-1)//2 if data.ndim == 3 else 0
    temps = np.asarray([start_K, end_K], float)
    if (not p or data.shape != (3, 2*p+1, 4*p+1) or not np.isfinite(data).all()
            or type(depth) is not int or depth < 0 or not 0 < dt < np.inf
            or len(counts) != 3 or counts[0] != 5*counts[1] or counts[0] % 10 or min(counts) <= 0
            or temps.shape != (2, np.prod(np.asarray(counts)+1)) or not np.isfinite(temps).all()):
        raise ValueError("expected compatible fixture traces, positive step and nonnegative depth")
    n = lcm(p, counts[0]//10)
    a, b, rate = (_refine(grid, n) for grid in data)
    pressure = np.array([_controls(g) for g in (a, dt*rate, b-a-dt*rate)])
    x, y = np.meshgrid(np.linspace(.018, SIZE[0], n+1), np.linspace(0., SIZE[1], 2*n+1),
                       indexing="ij")
    points = np.column_stack([x.ravel(), y.ravel(), np.zeros(x.size)])
    interpolation = basis(points, counts, "P1")
    nodes = (interpolation @ temps.T).T.reshape(2, n+1, 2*n+1)
    if moments:
        nodes = np.concatenate([nodes, [x-.018, y]], axis=0)
    fields = len(nodes)
    u, v = nodes[:, :-1, :-1], nodes[:, 1:, 1:]
    theta = np.concatenate([np.stack([u, v, w], axis=-1).reshape(fields, -1, 3)
                            for w in (nodes[:, 1:, :-1], nodes[:, :-1, 1:])], axis=1)
    children = _children()

    if local:
        # Transport three original triangle hats through the subdivision.
        # Assemble onto thermal nodes only once, even on nonmatching grids.
        hats = np.broadcast_to(np.eye(3)[:, None], (3, pressure.shape[1], 3))
        theta = np.concatenate([theta, hats])
        fields += 3

    def bounds(blocks, temperatures, level):
        lohi = np.vstack([_limits(blocks, temperatures[:2]),
                          *(_limits(blocks, temperatures[:2], d) for d in temperatures[2:])])
        if level == depth:
            return lohi if local else lohi.sum(axis=1)
        a, b, c = blocks
        controls = np.stack([a, a+.5*b, a+b+c])
        mixed = (controls.min(axis=(0, 2, 3)) < 0) & (controls.max(axis=(0, 2, 3)) > 0)
        result = lohi.copy() if local else lohi[:, ~mixed].sum(axis=1)
        selected = np.flatnonzero(mixed)
        for k in range(0, len(selected), 128):
            ids = selected[k:k+128]
            sub = children @ blocks[:, ids, None] @ children.transpose(0, 2, 1)
            temp = children @ temperatures[:, ids, None, :, None]
            refined = bounds(sub.reshape(3, -1, 3, 3), temp.reshape(fields, -1, 3), level+1)
            if local:
                result[:, ids] = .25*refined.reshape(len(lohi), len(ids), 4).sum(axis=2)
            else:
                result += .25*refined
        return result

    scale = .4*1.e3*dt*SIZE[0]*SIZE[1]/(10*pressure.shape[1])
    rows = scale*bounds(pressure, theta, 0)
    result = rows.sum(axis=1) if local else rows
    out = dict(lower_J=result[0], upper_J=result[1], depth=depth)
    if moments:
        out["moment_Jm"] = result[2:6].reshape(2, 2).tolist()
    if local:
        site = np.arange(len(points)).reshape(n+1, 2*n+1)
        ids = np.concatenate([np.stack([site[:-1, :-1], site[1:, 1:], w], axis=-1).reshape(-1, 3)
                              for w in (site[1:, :-1], site[:-1, 1:])])
        corners = rows[-6:].reshape(3, 2, -1).transpose(2, 0, 1).reshape(-1, 2)
        loads = interpolation[ids.ravel()].T @ corners
        active = np.unique(interpolation.indices[interpolation.data > 0.])
        out.update(node_ids=active.tolist(), nodal_J=loads[active].tolist(),
                   inverted_ids=active[loads[active, 0] > loads[active, 1]].tolist())
    return out


def moving_robin(start_nm, end_nm, rate_nm_s, dt, counts, order):
    """Return earlier and later nodal W/K blocks in the time-average contact load."""
    from scipy.sparse import csr_matrix, diags

    from .fixture_cuts import quadrature

    if type(order) is not int or order < 1 or not 0 < dt < np.inf:
        raise ValueError("positive Gauss count and step required")
    start, end, rate = np.asarray([start_nm, end_nm, rate_nm_s], dtype=float)
    if (start.ndim != 2 or len(start) < 3 or len(start) % 2 != 1
            or start.shape[1] != 2*len(start)-1 or not np.isfinite([start, end, rate]).all()
            or len(counts) != 3 or counts[0] != 5*counts[1] or counts[0] % 10 or min(counts) <= 0):
        raise ValueError("expected a finite P2 trace and registered thermal counts")
    size = np.prod(np.asarray(counts)+1)
    earlier = later = csr_matrix((size, size))
    x, w = np.polynomial.legendre.leggauss(order)
    for s, weight in zip(.5*(1+x), .5*w):
        grid = start+s*((1-s)*dt*rate+s*(end-start))
        _, _, points, force = quadrature(grid, "P1", counts[0]//10, 12)
        if not len(force):
            continue
        H = basis(points, counts, "P1")
        block = H.T @ diags(.4*weight*force) @ H
        earlier = earlier+(1-s)*block
        later = later+s*block
    return earlier, later


def temporal_robin(start_nm, end_nm, rate_nm_s, dt, counts, order, *, depth=0):
    """Split the pressure polynomial in time at each full-face spatial Gauss site."""
    from scipy.sparse import csr_matrix, diags

    grids = np.asarray([start_nm, end_nm, rate_nm_s], float)
    p = (grids.shape[1]-1)//2 if grids.ndim == 3 else 0
    if (not p or grids.shape != (3, 2*p+1, 4*p+1) or not np.isfinite(grids).all()
            or type(depth) is not int or depth < 0
            or type(order) is not int or order < 2 or not 0 < dt < np.inf
            or len(counts) != 3 or counts[0] != 5*counts[1] or counts[0] % 10 or min(counts) <= 0):
        raise ValueError("expected a registered fixture, positive step and order >= 2")
    n = lcm(p, counts[0]//10)
    x, w = np.polynomial.legendre.leggauss(order)
    u, v = (a.ravel() for a in np.meshgrid(.5*(1+x), .5*(1+x), indexing="ij"))
    bary = np.stack([u, (1-u)*v, (1-u)*(1-v)], axis=1)
    # Normalized reference weights, then physical area per triangle.
    area = .5*(1-u)*np.kron(w, w)*SIZE[0]*SIZE[1]/(40*n*n)
    start, end, rate = [_controls(_refine(g, n)) for g in grids]
    data = np.array([start, dt*rate, end-start-dt*rate])
    origin = np.indices((n, 2*n)).reshape(2, -1).T
    triangles = np.vstack([origin[:, None]+[[0, 0], [1, 1], pos] for pos in ([1, 0], [0, 1])])
    children = _children()

    def batches(blocks, corners, level):
        # Bernstein coefficients in space and time. Strictly nonpositive
        # blocks are open. Only mixed blocks need extra spatial subdivision.
        a, b, c = blocks
        controls = np.stack([a, a+.5*b, a+b+c])
        possible = controls.max(axis=(0, 2, 3)) > 0
        split = possible & (controls.min(axis=(0, 2, 3)) < 0) & (level < depth)
        accepted = np.flatnonzero(possible & ~split)
        batch_size = max(1, 65536//(order*order))
        for k in range(0, len(accepted), batch_size):
            ids = accepted[k:k+batch_size]
            yield blocks[:, ids], corners[ids], level
        mixed = np.flatnonzero(split)
        for k in range(0, len(mixed), 512):
            ids = mixed[k:k+512]
            sub = children @ blocks[:, ids, None] @ children.transpose(0, 2, 1)
            pts = children @ corners[ids, None]
            yield from batches(sub.reshape(3, -1, 3, 3), pts.reshape(-1, 3, 2), level+1)

    size = np.prod(np.asarray(counts)+1)
    earlier = later = csr_matrix((size, size))
    for blocks, corners, level in batches(data, triangles, 0):
        a, b, c = np.einsum("ki,mlij,kj->mlk", bary, blocks, bary)
        sites = (bary @ corners).reshape(-1, 2)
        xy = sites*[.002/n, SIZE[1]/(2*n)]+[.018, 0.]
        H = basis(np.column_stack([xy, np.zeros(len(xy))]), counts, "P1")
        for previous in (True, False):
            first = np.full_like(a, float(previous))
            moment = _weighted(a, b, c, first, 1-first)
            weight = (.4e3*area*moment/(4**level)).ravel()
            block = H.T @ diags(weight) @ H
            if previous:
                earlier = earlier+block
            else:
                later = later+block
    return earlier, later


def frozen_temperature(local, required_J, capacity_J_K, free, observe, mass):
    """One-step endpoint error from an exchange interval on a frozen pressure path.

    required_J is dt*(rhs - system @ candidate) before moving Robin exchange.
    All other loads and the preceding temperature are fixed. The exact moving
    Robin endpoint derivative is positive semidefinite for affine temperature.
    """
    if mass not in ("consistent", "lumped"):
        raise ValueError("unknown heat capacity")
    capacity = np.asarray(capacity_J_K, float)
    required = np.asarray(required_J, float)
    ids = np.asarray(local["node_ids"])
    limits = np.asarray(local["nodal_J"], float)
    if (capacity.ndim != 1 or required.shape != capacity.shape or min(capacity) <= 0
            or not np.isfinite(capacity).all() or not np.isfinite(required).all()
            or limits.shape != (len(ids), 2) or not np.isfinite(limits).all()
            or ids.dtype.kind not in "iu" or len(np.unique(ids)) != len(ids)
            or np.any(ids < 0) or np.any(ids >= len(capacity))):
        raise ValueError("expected positive capacities and finite nodal energy limits")
    if np.any(limits[:, 0] > limits[:, 1]):
        return dict(unresolved="inverted nodal intervals")
    magnitude = abs(required)
    magnitude[ids] = np.max(abs(required[ids, None]-limits), axis=1)
    # P1 consistent element capacity = (I + 11ᵀ) / 5 times
    # its diagonal lumped counterpart. Drop the nonnegative rank-one part.
    diagonal = capacity[free]*(.2 if mass == "consistent" else 1.)
    dual = np.linalg.norm(magnitude[free]/np.sqrt(diagonal))
    station = dual*np.sqrt(observe[:, free].power(2) @ (1/diagonal))
    return dict(dual_sqrt_JK=float(dual), max_free_K=float(dual/np.sqrt(min(diagonal))), station_K=station.tolist(),
                max_station_K=float(max(station)))


def frozen_history(local, previous, start_nm, end_nm, rate_nm_s, dt, capacity_J_K,
                   free, observe, mass):
    """Propagate capacity norm from zero initial error along prescribed shoe traces."""
    if "unresolved" in local or (previous and "unresolved" in previous):
        return dict(unresolved="missing local or earlier exchange bound")
    diagonal = np.asarray(capacity_J_K)[free]*(.2 if mass == "consistent" else 1.)
    controls = (start_nm, start_nm+.5*dt*rate_nm_s, end_nm)
    peak = max(0., *(float(_controls(grid).max()) for grid in controls))
    # Earlier-temperature block F is PSD. P1 interpolation rows have norm
    # at most one. Integrate (1-s) over normalized time and bound by area.
    area = SIZE[0]*SIZE[1]/10
    rho = .5*dt*.4e3*peak*area/min(diagonal)
    # In capacity coordinates ||I-C^(-1/2) F C^(-1/2)|| <= max(1,rho-1).
    factor = max(1., rho-1.)
    prior = 0. if previous is None else previous["capacity_norm_sqrt_JK"]
    norm = factor*prior+local["dual_sqrt_JK"]
    stations = norm*np.sqrt(observe[:, free].power(2) @ (1/diagonal))
    return dict(peak_upper_nm=peak, earlier_ratio_upper=rho, propagation=factor,
                capacity_norm_sqrt_JK=norm, station_K=stations.tolist(),
                max_station_K=float(max(stations)), max_free_K=float(norm/np.sqrt(min(diagonal))))
