"""Common sample deviations across Laplace rates of two used records."""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import linprog

from .fin_rates import SECOND, SHA256, constraints_for, transform


def combine(records, weights, k, shift_mm=0., gain_radius=.05, offset_K=.5, iterations=32):
    """Find nonnegative combinations exposing conflicts hidden by separate moments."""
    matrix, rhs, lo, hi = constraints_for(records, k, shift_mm, gain_radius, offset_K)
    if (weights.ndim != 2 or weights.shape[0] != len(records) or not np.isfinite(weights).all()
            or np.any(weights < 0) or not np.allclose(weights.sum(1), records[:, 4], rtol=1e-12, atol=1e-14)
            or type(iterations) is not int or iterations < 1):
        raise ValueError("check sample weights and iteration count")
    # Optimize a mixture of the four physical inequalities per moment.
    # The two zero constraints are incorporated by enumerating calibration corners.
    rows, target = matrix[:-2, :3], rhs[:-2]
    gmax = 1+gain_radius
    corners = np.array([[g, g*u, v] for g, u, v in product(
        (1-gain_radius, gmax), (-offset_K, offset_K), (-offset_K, offset_K))])
    residual = corners@rows.T-target
    near, far = coefficients(lo, hi, 0)
    return sample_bound(residual, near, far, weights, gmax, iterations)


def coefficients(lo, hi, runs):
    # Map raw near and far errors to the four physical moment inequalities,
    # then to the four initial reading inequalities per run.
    n = len(lo)
    index = np.arange(n)
    a, b = np.zeros((2, 4*n+4*runs, n+runs))
    a[index, index], a[index+n, index], a[index+2*n, index] = lo, -hi, -1.
    b[index, index], b[index+n, index], b[index+3*n, index] = -1., 1., -1.
    for j in range(runs):
        i = 4*n+4*j
        a[i:i+2, n+j] = [1., -1.]
        b[i+2:i+4, n+j] = [1., -1.]
    return a, b


def sample_bound(residual, near_map, far_map, weights, gmax, iterations):
    """Search for a nonnegative mixture against all calibration corners."""
    # Normalize the worst calibration margin to at least one. The search
    # cap controls conditioning only. Recheck each candidate independently.
    planes = list(np.c_[-residual, np.zeros(len(residual))])
    bounds = [-1.]*len(planes)
    planes.append(np.r_[np.ones(residual.shape[1]), 0.])
    bounds.append(1e4)
    best = dict(sample_floor_K=0., multipliers=None)
    for count in range(1, iterations+1):
        fit = linprog(np.r_[np.zeros(residual.shape[1]), 1.], planes, bounds,
                      options=dict(primal_feasibility_tolerance=1e-9,
                                   dual_feasibility_tolerance=1e-9))
        if not fit.success:
            return dict(best, iterations=count, stopped=fit.message)
        m = np.maximum(fit.x[:-1], 0.)
        margin = float(np.min(residual@m))
        near = (m@near_map)@weights
        far = (m@far_map)@weights
        support = float(gmax*abs(near).sum()+abs(far).sum())
        if support > 0 and margin/support > best["sample_floor_K"]:
            best = dict(sample_floor_K=margin/support, multipliers=m.tolist(),
                        margin=margin, support=support)
        if support <= fit.fun+1e-7:
            return dict(best, iterations=count, stopped="support tolerance")
        # Add the exact maximizing sample sign pattern for these coefficients.
        a = gmax*(weights@np.sign(near))
        b = weights@np.sign(far)
        planes.append(np.r_[near_map@a+far_map@b, -1.])
        bounds.append(0.)
    return dict(best, iterations=count, stopped="iteration limit")


def study(first, second, iterations=32):
    pairs = [transform(first, SHA256, 50.), transform(second, SECOND, 50.)]
    records = np.vstack([a for a, _ in pairs])
    weights = block_diag(*(w for _, w in pairs))
    return [dict(k_W_mK=k if np.isfinite(k) else "fast", shift_mm=s,
                 **combine(records, weights, k, s, iterations=iterations))
            for k in (3.74382, 15., np.inf) for s in (0., .25, .5, 1.)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("--iterations", type=int, default=32)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
