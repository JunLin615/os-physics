"""Apply shared sample deviations to both the initial readings and all moments."""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag


from .fin_initial import initial_system
from .fin_support import coefficients, sample_bound
from .fin_rates import SECOND, SHA256, transform


def bound(records, starts, maps, k, spacing, budget_K=.5, iterations=16):
    if type(iterations) is not int or iterations < 1:
        raise ValueError("positive iteration count required")
    rows, rhs, lo, hi = initial_system(records, starts, k, 1., spacing, budget_K)
    n, count = len(records), len(starts)
    if len(maps) != count or any(w.ndim != 2 or len(w) != n//count or w.shape[1] < 2 for w in maps):
        raise ValueError("match moment rows to sample maps")
    weights = block_diag(*maps)
    if (np.any(weights < 0) or not np.allclose(weights.sum(1), records[:, 4], rtol=1e-12, atol=1e-14)):
        raise ValueError("check moment weights")
    initial = np.zeros((count, weights.shape[1]))
    initial[np.arange(count), np.cumsum([0]+[w.shape[1] for w in maps[:-1]])] = 1.
    weights = np.vstack([weights, initial])
    # Replace the offset and initial bounds by exact calibration corners.
    keep = list(range(4*n))+[4*n+2+6*j+i for j in range(count) for i in range(4)]
    rows, rhs = rows[keep], rhs[keep]
    corners = np.array([[g, g*u, v, 0., *(g*x for x in start)]
                        for g, u, v in product((.95, 1.05), (-.5, .5), (-.5, .5))
                        for start in product((-budget_K, budget_K), repeat=count)])
    violation = corners@rows.T-rhs
    a, b = coefficients(lo, hi, count)
    return sample_bound(violation, a, b, weights, 1.05, iterations)


def study(first, second, cells=8, iterations=16, budget_K=.5):
    if type(cells) is not int or cells < 1:
        raise ValueError("positive spacing count required")
    pairs = [transform(first, SHA256, 50.), transform(second, SECOND, 50.)]
    records = np.vstack([data for data, w in pairs])
    maps = [w for data, w in pairs]
    starts = np.array([np.loadtxt(path, delimiter=",", skiprows=1, usecols=(2, 3), max_rows=1)
                       for path in (first, second)])
    edges = np.linspace(-2., 2., cells+1)
    results = []
    for k in (3.74382, 15., np.inf):
        rows = [dict(spacing_mm=[7+a, 7+b],
                     **bound(records, starts, maps, k, (a, b), budget_K, iterations))
                for a, b in zip(edges, edges[1:])]
        results.append(dict(k_W_mK=k if np.isfinite(k) else "fast", rows=rows,
                            min_floor_K=min(x["sample_floor_K"] for x in rows)))
    return dict(cells=cells, iterations=iterations, budget_K=budget_K, candidates=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("--cells", type=int, default=8)
    parser.add_argument("--iterations", type=int, default=16)
    parser.add_argument("--budget-K", type=float, default=.5)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
