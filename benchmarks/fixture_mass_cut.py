"""Enclose the initial contact tangent by integrating clipped P2 products."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import splu

from os_physics.stop_bounds import matrix_bounds

from .fixture_initial_ramp import prepare
from .fixture_mass_rk import model
from .fixture_pressure import _controls, tangent
from .fixture_transfer import SIZE


def enclosure(grid_m, depth):
    """Lower and upper matrices (N/m), and pressure missed by the lower cut (N)."""
    grid = np.asarray(grid_m, float)
    p = (len(grid)-1)//2 if grid.ndim == 2 else 0
    if (not p or grid.shape != (2*p+1, 4*p+1) or not np.isfinite(grid).all()
            or type(depth) is not int or depth < 0):
        raise ValueError("finite shoe grid and nonnegative depth required")
    shapes = np.stack([_controls(row.reshape(grid.shape)) for row in np.eye(grid.size)], axis=-1)
    scale = 1.e12*SIZE[0]*SIZE[1]/(10*len(shapes))
    return matrix_bounds(shapes, grid, scale, depth)


def audit(grid, jac, trace_gram, gain, depth):
    return compare_cut(grid, jac, trace_gram, gain, depth, enclosure(grid, depth))


def force_interval(grid, jac, root, gain, bounds):
    """Force discrepancy in the dual norm specified by root and gain."""
    lower, _, missed = bounds
    pressure = np.linalg.norm(root.T @ ((lower-jac) @ grid.ravel()))
    return max(0., pressure-gain*missed), pressure+gain*missed


def compare_cut(grid, jac, trace_gram, gain, depth, bounds):
    lower, upper, missed = bounds
    root = np.linalg.cholesky(trace_gram)
    errors = [root.T @ (matrix-jac) @ root for matrix in (lower, upper)]
    low, high = map(np.linalg.eigvalsh, errors)
    lo, hi = low[0], high[-1]
    minimum, maximum = force_interval(grid, jac, root, gain, bounds)
    return dict(depth=depth, eigen_interval_per_s2=[lo, hi],
                norm_min_per_s2=max(0., low[-1], -high[0]),
                force_min_sqrtkg_m_s2=minimum,
                active_m2=[lower.sum()*1.e-12, upper.sum()*1.e-12],
                missed_N=missed, force_error_sqrtkg_m_s2=maximum)


def check(depths=(4, 6, 8), orders=(12,)):
    from .fixture_mass_tube import controls

    run = prepare()
    if "unresolved" in run:
        return run
    op = {}
    try:
        model(run, operators=op)
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), stage="initial")
    trace, grid = op["trace"], op["penetration_m"]
    trace_gram = trace @ splu(op["mass"].tocsc()).solve(trace.T.toarray())
    basis = controls(grid.shape)
    gain = np.sqrt(np.max(np.sum((basis @ trace_gram)*basis, axis=1)))
    cases = []
    for order in orders:
        jac = tangent(grid, order)[1].toarray()
        cases.extend(dict(order=order, **audit(grid, jac, trace_gram, gain, d)) for d in depths)
    return dict(reference_order=run["cut_order"], cases=cases)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--depths", type=int, nargs="+", default=(4, 6, 8))
    p.add_argument("--orders", type=int, nargs="+", default=(12,))
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
