"""Post-score causal TC2-to-TC3 transfer of piecewise linear excess temperatures."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.special import erf, erfc

from .fin_rates import C, D, L, RHO, SECOND, SHA256

M = np.sqrt(4*(39.1085/3.74382)/D)


def integrals(t, distance, diffusivity):
    """Cumulative mass and first moment of the decaying half-line boundary kernel."""
    t = np.asarray(t, float)
    if (not 0 < distance < L or not 0 < diffusivity < np.inf or
            np.any(t < 0) or not np.isfinite(t).all()):
        raise ValueError("check time, distance and diffusivity")
    s = np.sqrt(diffusivity*t)
    x = np.divide(distance, 2*s, where=s > 0, out=np.full_like(s, np.inf))
    earlier = .5*np.exp(-distance*M)*erfc(x-M*s)
    later = .5*np.exp(distance*M)*erfc(x+M*s)
    return earlier+later, (earlier-later)*distance/(2*diffusivity*M)


def history(t, near, distance, k):
    """Exact linear-segment integrals on the recorded centisecond clock."""
    tick = np.rint(t*100).astype(int)
    if (len(t) < 2 or tick[0] != 0 or not np.all(np.diff(tick) > 0)
            or not np.array_equal(t, tick/100) or t.shape != near.shape or not np.isfinite(near).all()):
        raise ValueError("expected finite samples on increasing centisecond clock from zero")
    diffusivity = k/(RHO*C)
    mass, moment = integrals(np.arange(tick[-1]+1)/100, distance, diffusivity)
    slope = np.diff(near)*100/np.diff(tick)
    signal = np.zeros(len(tick))
    for i in range(1, len(tick)):
        ages = tick[i]-tick[:i+1]
        dm, dm1 = -np.diff(mass[ages]), -np.diff(moment[ages])
        signal[i] = near[1:i+1]@dm-slope[:i]@(dm1-(ages[1:]/100)*dm)
    # Remove the filtered uniform start at TC2 and add its direct value at TC3.
    factor = np.exp(-diffusivity*M**2*t)
    factor[1:] *= erf(distance/(2*np.sqrt(diffusivity*t[1:])))
    return signal, mass[tick], factor


def image_tail(distance, remaining):
    """Total absolute mass bound on all omitted insulated-tip images."""
    if not 0 < distance < remaining:
        raise ValueError("sensor must lie between boundary and tip")
    return (np.exp(-M*(2*remaining-distance))+np.exp(-M*(2*remaining+distance)))/(
        -np.expm1(-2*M*remaining))


def cell(runs, left, right, endpoints):
    """Relax common calibration as a convex mixture of the endpoint models."""
    tail = image_tail(.001*right, L-.008)
    # Kernel second derivative has L1 norm <= 6/d^2. Distances cancel in mm.
    remainder = .75*((right-left)/left)**2
    # Each endpoint block holds its share of g, g*u and the two g*U values.
    # The last two variables are the common far zero and error budget.
    matrices, limits = [], []
    width = 4*len(endpoints)+2
    for j, (t, a, b) in enumerate(runs):
        parts = []
        for values in endpoints:
            y, mass, start = values[j]
            w = np.zeros((len(t), 2))
            w[:, j] = start
            parts.append(np.c_[y, -mass, w])
        model = np.column_stack([*parts, np.ones(len(t))])
        # All masses are bounded by the smallest-distance steady gain.
        allowance = np.full(len(t), -(1+1.05*(np.exp(-M*.001*left)+tail)))
        extra = 1.05*(tail+remainder)*(max(abs(a))+1.)
        matrices.extend([np.c_[model, allowance], np.c_[-model, allowance]])
        limits.extend([b+extra, -b+extra])
        # The exact first-value conditions have no kernel allowance.
        first = np.zeros(width)
        first[0:-2:4], first[1:-2:4], first[2+j:-2:4] = a[0], -1., -1.
        far = np.r_[model[0], 0.]
        pair = np.array([first, -first, far, -far])
        pair[:, -1] = [-1.05, -1.05, -1., -1.]
        matrices.append(pair)
        limits.append(np.array([0., 0., b[0], -b[0]]))
    total = np.zeros(width)
    total[0:-2:4] = 1.
    matrices.append(np.stack([total, -total]))
    limits.append(np.array([1.05, -.95]))
    for base in range(0, width-2, 4):
        for index in (1, 2, 3):
            pair = np.zeros((2, width))
            pair[:, base] = -.5
            pair[:, base+index] = [1., -1.]
            matrices.append(pair)
            limits.append(np.zeros(2))
    rows, rhs = np.vstack(matrices), np.concatenate(limits)
    fit = linprog(np.eye(width)[-1], rows, rhs,
                  bounds=([(0., None)]+[(None, None)]*3)*len(endpoints)+[(-.5, .5), (0, None)],
                  options=dict(primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9))
    if not fit.success:
        raise ArithmeticError(fit.message)
    g, u, w1, w2 = fit.x[:-2].reshape(-1, 4).sum(axis=0)
    v, e = fit.x[-2:]
    return dict(spacing_mm=[left, right], sample_floor_K=float(e), image_mass=float(tail),
                interpolation_mass=remainder, gain=float(g), zeros_K=[float(u/g), float(v)],
                starts_K=[float(w1/g), float(w2/g)],
                max_violation_K=max(0., float(np.max(rows@fit.x-rhs))))


def cover(runs, left=5., right=9., cells=32, k=15.):
    if (not 5 <= left <= right <= 9 or not 0 < k < np.inf or type(cells) is not int
            or cells < 1 or len(runs) != 2):
        raise ValueError("check two runs, spacing between 5 and 9 mm, cell count and conductivity")

    def point(d):
        return [history(t, a, .001*d, k) for t, a, b in runs]

    previous = point(left)
    rows = []
    edges = np.linspace(left, right, cells+1)
    for a, b in zip(edges, edges[1:]):
        endpoints = [previous] if a == b else [previous, point(b)]
        rows.append(cell(runs, a, b, endpoints))
        previous = endpoints[-1]
    return dict(k_W_mK=k, cells=cells, rows=rows,
                min_floor_K=min(row["sample_floor_K"] for row in rows))


def screen(runs, spacing_mm=7.8, k=15.):
    return cover(runs, spacing_mm, spacing_mm, 1, k)["rows"][0]


def records(first, second):
    runs = []
    for path, expected in ((first, SHA256), (second, SECOND)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError("expected unchanged v1 50ss1 and 50ss2 in order")
        runs.append(np.loadtxt(path, delimiter=",", skiprows=1, usecols=(0, 2, 3), unpack=True))
    return runs


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("--spacing-mm", nargs="+", type=float, default=[7., 7.8, 8.])
    parser.add_argument("--cells", type=int)
    parser.add_argument("--k", type=float, default=15.)
    args = parser.parse_args()
    data = records(args.first, args.second)
    if args.cells is None:
        for spacing in args.spacing_mm:
            print(json.dumps(screen(data, spacing, args.k), allow_nan=False))
    else:
        print(json.dumps(cover(data, cells=args.cells, k=args.k), allow_nan=False))
