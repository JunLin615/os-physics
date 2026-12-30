"""Necessary sample error with arbitrary bounded initial profiles downstream of TC2."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.signal import fftconvolve
from scipy.special import erf

from .fin_causal import C, L, M, RHO, image_tail, integrals, records


def transfer(t, near, d, alpha):
    """Superpose the initial step and slope jumps on the centisecond grid."""
    ticks = np.rint(t*100).astype(int)
    if (len(t) < 2 or ticks[0] or not np.all(np.diff(ticks) > 0)
            or not np.array_equal(t, ticks/100) or t.shape != near.shape
            or not np.isfinite(near).all()):
        raise ValueError("need finite data at increasing centiseconds from zero")
    grid = np.arange(ticks[-1]+1)/100
    mass, moment = integrals(grid, d, alpha)
    jumps = np.zeros_like(grid)
    jumps[ticks[:-1]] = np.diff(np.diff(near)/np.diff(t), prepend=0.)
    signal = near[0]*mass[ticks]+fftconvolve(jumps, grid*mass-moment)[ticks]
    signal[0] = 0.
    return signal, mass[ticks]


def memory(t, d, alpha):
    """Survival from a unit initial field, absorbing near end and no tip."""
    x = np.divide(d, 2*np.sqrt(alpha*t), out=np.full_like(t, np.inf, dtype=float), where=t > 0)
    return np.exp(-alpha*M*M*t)*erf(x)


def cover(runs, cells=32, k=15., initial_K=.5, near_K=0., far_K=0.):
    if (len(runs) != 2 or type(cells) is not int or cells < 1 or not 0 < k < np.inf
            or not all(0 <= x < np.inf for x in (initial_K, near_K, far_K))):
        raise ValueError("check runs, cells, conductivity and error allowances")
    alpha = k/(RHO*C)
    def endpoint(d):
        return [transfer(t, a, d, alpha) for t, a, b in runs]

    rows = []
    edges = np.linspace(.005, .009, cells+1)
    first = endpoint(edges[0])
    for lo, hi in zip(edges, edges[1:]):
        second = endpoint(hi)
        tail = image_tail(hi, L-.008)
        remainder = .75*((hi-lo)/lo)**2
        gain = np.exp(-M*lo)+tail
        # Variables are g_left, (gu)_left, g_right, (gu)_right, v, e.
        A = [[1, 0, 1, 0, 0, 0], [-1, 0, -1, 0, 0, 0]]
        rhs = [1.05, -.95]
        for i in (0, 2):
            for sign in (-1, 1):
                row = np.zeros(6)
                row[i:i+2] = [-.5, sign]
                A.append(row)
                rhs.append(0.)
        blocks, limits = [np.array(A)], [np.array(rhs)]
        for (t, a, b), (y, m), (z, n) in zip(runs, first, second):
            model = np.c_[y, -m, z, -n, np.ones_like(t)]
            extra = far_K + 1.05*(gain*near_K + initial_K*memory(t, hi, alpha)
                                   + (tail+remainder)*(max(abs(a))+.5))
            for sign in (-1, 1):
                blocks.append(np.c_[sign*model, np.full_like(t, -1.-1.05*gain, dtype=float)])
                limits.append(sign*b+extra)
        A, rhs = np.vstack(blocks), np.concatenate(limits)
        fit = linprog([0]*5+[1], A, rhs,
                      bounds=[(0, None), (None, None)]*2+[(-.5, .5), (0, None)],
                      options=dict(primal_feasibility_tolerance=1e-9))
        if not fit.success:
            raise ArithmeticError(fit.message)
        rows.append(dict(spacing_mm=[lo*1000, hi*1000], floor_K=fit.fun,
                         violation_K=max(0., float(max(A@fit.x-rhs)))))
        first = second
    return dict(k_W_mK=k, initial_K=initial_K, near_K=near_K, far_K=far_K,
                min_floor_K=min(r["floor_K"] for r in rows), rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    p.add_argument("--cells", type=int, default=32)
    p.add_argument("--k", type=float, default=15.)
    p.add_argument("--initial-K", type=float, default=.5)
    p.add_argument("--near-K", type=float, default=0.)
    p.add_argument("--far-K", type=float, default=0.)
    args = vars(p.parse_args())
    runs = records(args.pop("first"), args.pop("second"))
    print(json.dumps(cover(runs, **args), allow_nan=False))
