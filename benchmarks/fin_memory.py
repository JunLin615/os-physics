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


def startup(t, d, alpha, tau, gain):
    """Bound the combined rod, near and far memories in near signal units."""
    if tau == 0:
        return memory(t, d, alpha)
    r = np.exp(-t/(2*tau))
    # Old initial-field contribution, far sensor memory and subtracted near memory.
    old = memory(t/2, d, alpha)
    return np.minimum(1., r+old) + r*r + np.minimum(gain, gain*r+old)


def envelope(t, a, slope):
    """Smallest sup distance of a piecewise linear trace to a slope-limited one."""
    excess = 0.
    for sign in (-1., 1.):
        z = sign*a-slope*t
        excess = max(excess, np.max(z-np.minimum.accumulate(z)))
    return .5*excess


def variation(t, a, alpha, lo, gain, tail, slew):
    """Affine bounds (constant, coefficient of near uncertainty) on G*E*A'."""
    peak = 6**1.5*np.exp(-1.5)/np.sqrt(4*np.pi)*alpha/lo**2
    lines = [(gain*slew, 0.)]
    for slope in (0., .01, .025, .05, .1, .2, .4):
        lines.append((gain*slope+tail*slew+2*peak*envelope(t, a, slope), 2*peak))
    return lines


def cover(runs, cells=32, k=15., initial_K=.5, near_K=0., far_K=0.,
          lag_s=0., mismatch_s=0., slew=1., skew_s=0., curvature=0., slew_only=False):
    """Slew in indicated K/s for both channels, curvature in indicated K/s² for TC2."""
    if (len(runs) != 2 or type(cells) is not int or cells < 1 or not 0 < k < np.inf
            or not all(0 <= x < np.inf for x in
                       (initial_K, near_K, far_K, lag_s, mismatch_s, slew, skew_s, curvature))
            or mismatch_s > lag_s):
        raise ValueError("check runs, cells, conductivity and error allowances")
    alpha = k/(RHO*C)
    interval = max(np.max(np.diff(t)) for t, a, b in runs)
    interpolation = min(curvature*interval**2/8, slew*interval/2)
    boundary = near_K + interpolation
    readout = far_K + skew_s*slew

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
            initial = initial_K*startup(t, hi, alpha, lag_s, gain)
            lines = [(gain*slew, 0.)]
            if mismatch_s and not slew_only:
                lines = variation(t, a, alpha, lo, gain, tail, slew)
            # Any line is valid at every error level. Select for the 0.1 K question.
            intercept, coeff = min(lines, key=lambda line: line[0]+line[1]*(boundary+.1))
            propagated = gain + mismatch_s*coeff
            extra = readout + 1.05*(propagated*boundary + mismatch_s*intercept + initial
                                     + (tail+remainder)*(max(abs(a))+.5))
            for sign in (-1, 1):
                blocks.append(np.c_[sign*model, np.full(len(t), -1.-1.05*propagated)])
                limits.append(sign*b+extra)
        A, rhs = np.vstack(blocks), np.concatenate(limits)
        # Solve on a subset, then add the most violated rows until all pass.
        active = np.zeros(len(A), dtype=bool)
        active[:6] = active[6::64] = True
        for _ in range(64):
            fit = linprog([0]*5+[1], A[active], rhs[active],
                          bounds=[(0, None), (None, None)]*2+[(-.5, .5), (0, None)],
                          options=dict(primal_feasibility_tolerance=1e-9))
            if not fit.success:
                raise ArithmeticError(fit.message)
            violations = A@fit.x-rhs
            if max(violations) <= 2e-9:
                break
            active[np.argsort(violations)[-16:]] = True
        else:
            raise ArithmeticError("row generation stalled")
        rows.append(dict(spacing_mm=[lo*1000, hi*1000], floor_K=fit.fun,
                         violation_K=max(0., float(max(A@fit.x-rhs)))))
        first = second
    return dict(k_W_mK=k, initial_K=initial_K, near_K=near_K, far_K=far_K,
                lag_s=lag_s, mismatch_s=mismatch_s, slew_only=slew_only, slew_K_s=slew, skew_s=skew_s,
                curvature_K_s2=curvature, interpolation_K=interpolation,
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
    p.add_argument("--lag-s", type=float, default=0.)
    p.add_argument("--mismatch-s", type=float, default=0.)
    p.add_argument("--skew-s", type=float, default=0.)
    p.add_argument("--slew", type=float, default=1.)
    p.add_argument("--slew-only", action="store_true")
    p.add_argument("--curvature", type=float, default=0.)
    args = vars(p.parse_args())
    runs = records(args.pop("first"), args.pop("second"))
    print(json.dumps(cover(runs, **args), allow_nan=False))
