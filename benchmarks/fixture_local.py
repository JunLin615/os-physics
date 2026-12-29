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


def _sample(point, counts, method, delta, trace=None):
    ids, w, grad = _weights(point, counts, method)
    theta = w @ delta[ids]
    result = dict(delta_K=theta, gradient_K_m=(delta[ids] @ grad).tolist())
    if trace is None:
        return result
    if not abs(theta) <= 1:
        raise ValueError("outside synthetic material table")
    u = np.asarray(trace["displacement_m"])[ids]
    if method == "P1":
        # Linear temperature and quadratic displacement share tetrahedral vertices.
        mid = {tuple(sorted(pair)): v for pair, v in
               zip(trace["mid_edges"], trace["mid_displacement_m"])}
        du = u.T @ ((4*w[:, None]-1)*grad)
        for i, j in combinations(range(4), 2):
            v = mid[tuple(sorted((ids[i], ids[j])))]
            du += np.outer(v, 4*(w[i]*grad[j]+w[j]*grad[i]))
    else:
        du = u.T @ grad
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
