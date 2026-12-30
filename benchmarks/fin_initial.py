"""Uniform nonzero initial field on each of two previously used fin records."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from .fin_rates import C, D, RHO, SECOND, SHA256, constraints_for, moments


def initial_system(records, starts, k, shift_mm=1., spacing_change_mm=None,
                  budget_K=.5, gain_radius=.05, offset_K=.5):
    """Bound the point allowance after a run-specific uniform thermal start."""
    starts = np.asarray(starts, float)
    if (starts.ndim != 2 or starts.shape[1] != 2 or not len(starts)
            or not np.isfinite(starts).all() or len(records) % len(starts)
            or not 0 <= budget_K < np.inf):
        raise ValueError("expect matched run blocks, paired starts and a nonnegative initial budget")
    rows, rhs, lo, hi = constraints_for(records, k, shift_mm, gain_radius, offset_K, spacing_change_mm)
    n = len(starts)
    index = np.repeat(np.eye(n), len(records)//n, axis=0)
    gamma = 4*(39.1085/3.74382)*k/(D*RHO*C)
    p = records[:, 0]
    # Additional variables w = g * (near-channel initial signal), one per run.
    # Subtract p/(p+gamma)*w from both g-scaled near and unscaled far.
    component = index*(p/(p+gamma))[:, None]
    added = np.vstack(((1-lo[:, None])*component, (hi[:, None]-1)*component,
                       component, component, np.zeros((2, n))))
    matrix = [np.c_[rows, added]]
    gmax = 1+gain_radius
    for (a, b), unit in zip(starts, np.eye(n), strict=True):
        matrix.append(np.array([[a, -1., 0., -gmax, *(-unit)],
                                [-a, 1., 0., -gmax, *unit],
                                [0., 0., -1., -1., *(-unit)],
                                [0., 0., 1., -1., *unit],
                                [-budget_K, 0., 0., 0., *unit],
                                [-budget_K, 0., 0., 0., *(-unit)]]))
        rhs = np.r_[rhs, 0., 0., -b, b, 0., 0.]
    return np.vstack(matrix), rhs, lo, hi


def initial_floor(records, starts, k, shift_mm=1., spacing_change_mm=None,
                  budget_K=.5, gain_radius=.05, offset_K=.5):
    """Minimize the relaxed uniform-start radius with independent moment errors."""
    matrix, rhs, _, _ = initial_system(records, starts, k, shift_mm, spacing_change_mm,
                                       budget_K, gain_radius, offset_K)
    gmax, n = 1+gain_radius, len(starts)
    result = linprog([0., 0., 0., 1.]+[0.]*n, matrix, rhs,
                     bounds=[(1-gain_radius, gmax), (None, None), (-offset_K, offset_K),
                             (0, None)]+[(None, None)]*n,
                     options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
    if not result.success:
        raise ArithmeticError(result.message)
    g, u, v, e = result.x[:4]
    return dict(relaxed_floor_K=float(e), zeros_K=[float(u/g), float(v)], gain=float(g),
                initial_near_K=(result.x[4:]/g).tolist(),
                max_violation_K=float(max(0., np.max(matrix@result.x-rhs))))


def study(first, second, cells=32, shift_mm=1., budget_K=.5):
    if type(cells) is not int or cells < 1:
        raise ValueError("positive spacing count required")
    records = np.vstack([moments(first, SHA256, 50.), moments(second, SECOND, 50.)])
    starts = np.array([np.loadtxt(path, delimiter=",", skiprows=1, usecols=(2, 3), max_rows=1)
                       for path in (first, second)])
    edges = np.linspace(-2*shift_mm, 2*shift_mm, cells+1)
    out = []
    for k in (3.74382, 15., np.inf):
        rows = [dict(spacing_mm=[7+a, 7+b],
                     **initial_floor(records, starts, k, shift_mm, (a, b), budget_K))
                for a, b in zip(edges, edges[1:])]
        out.append(dict(k_W_mK=k if np.isfinite(k) else "fast", rows=rows,
                        best=min(rows, key=lambda row: row["relaxed_floor_K"])))
    return dict(cells=cells, shift_mm=shift_mm, budget_K=budget_K, candidates=out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("--cells", type=int, default=32)
    parser.add_argument("--shift-mm", type=float, default=1.)
    parser.add_argument("--budget-K", type=float, default=.5)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
