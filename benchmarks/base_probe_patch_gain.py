"""Fit both delayed Ritz windows to one synthetic Q2 observation with shared gain."""
import argparse
import json

import numpy as np

from .base_probe_patch_bias import traces
from .base_probe_ritz import problem


def ranges(offsets, ritz, target, gain, tolerance, tail, margin, sign):
    """Project the constraints in fractional delay t and inverse positive gain v."""
    lo = np.zeros(len(offsets)-1)
    hi = np.ones_like(lo)
    lower = [(1/gain[1], 0.)]
    upper = [(1/gain[0], 0.)]

    def restrict(a, b):
        # a + b t <= 0, including zero slopes
        nonlocal lo, hi
        edge = np.divide(-a, b, out=np.zeros_like(lo), where=b != 0.)
        lo = np.maximum(lo, np.where(b < 0., edge, 0.))
        hi = np.minimum(hi, np.where(b > 0., edge, 1.))
        hi = np.where((b == 0.) & (a > 0.), -1., hi)

    for y, q, e, m in zip(ritz.T, target, tail, margin, strict=True):
        for side in (-1., 1.):
            # side*(y(t)-q*v) <= (tolerance + sign*e)*v + sign*m
            a, b = side*y[:-1]-sign*m, side*np.diff(y)
            c = side*q+tolerance+sign*e
            if c == 0:
                restrict(a, b)
            else:
                (lower if c > 0 else upper).append((a/c, b/c))

    for a, b in lower:
        for c, d in upper:
            restrict(a-c, b-d)
    intervals = []
    for i in np.flatnonzero(lo <= hi):
        left, right = offsets[i]+(offsets[i+1]-offsets[i])*np.array([lo[i], hi[i]])
        if intervals and intervals[-1][1] >= left:
            intervals[-1][1] = float(right)
        else:
            intervals.append([float(left), float(right)])
    return intervals


def minimax(offsets, ritz, target, gain, tail, margin, iterations):
    """Bracket the best possible largest absolute discrepancy in metres."""
    if type(iterations) is not int or iterations < 1:
        raise ValueError("positive integer iteration count required")
    # The first clock sample at minimum gain supplies a finite upper start.
    start = float(np.max(abs(gain[0]*ritz[0]-target)+tail+gain[0]*margin))
    report = {}
    for label, sign in (("necessary", 1), ("sufficient", -1)):
        low, high = 0., start
        for _ in range(iterations):
            trial = (low+high)/2
            if ranges(offsets, ritz, target, gain, trial, tail, margin, sign):
                high = trial
            else:
                low = trial
        report[label+"_m"] = [low, high]
    return report


def lag_sensitivity(p):
    """Uniform change per second of Ritz lag error, with fixed initial rest."""
    meta, square, projection, force, _, _, _ = problem(p, (.07, .09, .05, .07), (0., 0.))
    variation = abs(force[0])+abs(np.diff(force, axis=0)).sum(axis=0)
    width = np.diff(np.asarray(meta["windows_s"]))
    # The unfiltered moving mean derivative can use the velocity bound
    # or the displacement change divided by the exposure width.
    factor = np.minimum(1/np.sqrt(square), 4/(width*square))
    return factor @ (abs(projection)*variation)


def covered(offsets, offset, shifts):
    i = int(np.argmin(abs(offsets-offset)))
    if not abs(offsets[i]-offset) < 1e-12:
        raise ValueError("Q2 reference delay must lie on the grid")
    indices = [i]
    for shift in shifts:
        j = int(np.argmin(abs(offsets-offset-shift)))
        if not abs(offsets[j]-offset-shift) < 1e-12:
            raise ValueError("shifted Q2 windows must lie on the covered grid")
        indices.append(j)
    # Stack every observation before projecting out one common gain.
    # Each extra window pair uses the same fractional offset within a tick.
    base = np.arange(i-min(indices), len(offsets)+i-max(indices))
    if len(base) < 2:
        raise ValueError("no common delay interval")
    return indices, base


def study(n=4, p=5, count=128, per_ms=100, gain=(.99, 1.01), tolerance=1e-8, offset=.03707,
          shifts=(), iterations=None):
    if not 0 < gain[0] <= gain[1] < np.inf or not 0 <= tolerance < np.inf:
        raise ValueError("positive gain and finite nonnegative tolerance required")
    q, offsets, ritz, margin = traces(n, p, count, per_ms)
    indices, base = covered(offsets, offset, shifts)
    i = indices[0]
    actual = offsets[indices]-offsets[i]
    offsets = offsets[base]
    ritz = np.column_stack([ritz[base+(j-i)] for j in indices])
    margin = np.tile(margin, len(indices))
    target = np.asarray(q["corrected_m"])[indices].ravel().tolist()
    tail = np.asarray(q["window_bound_m"])[indices].ravel().tolist()
    result = dict(n=n, p=p, count=count, per_ms=per_ms, gain=list(gain),
                  tolerance_m=tolerance, offset_s=float(q["offsets_s"][i]), synthetic_m=target,
                  shifts_s=actual.tolist(), covered_s=offsets[[0, -1]].tolist(),
                  tail_m=tail, interpolation_m=margin.tolist(), cut_check=q["cut_check"])
    for label, limits in (("fixed", (1., 1.)), ("variable", gain)):
        result[label] = {key: ranges(offsets, ritz, target, limits, tolerance, tail, margin, sign)
                         for key, sign in (("inner_s", -1), ("outer_s", 1))}
    if iterations is not None:
        result["minimax"] = minimax(offsets, ritz, target, gain, tail, margin, iterations)
        rate = float(max(lag_sensitivity(p))*gain[1])
        excess = max(0., result["minimax"]["necessary_m"][0]-tolerance)
        result["max_lag_sensitivity_m_s"] = rate
        if rate > 0.:
            result["required_lag_change_s"] = excess/rate
    witnesses = []
    result["witnesses"] = witnesses
    for a, b in result["variable"]["inner_s"]:
        t = (a+b)/2
        value = np.array([np.interp(t, offsets, y) for y in ritz.T])
        low, high = gain
        for side in (-1., 1.):
            for c, d in zip(side*value+margin, side*np.asarray(target)+tolerance-tail, strict=True):
                if c > 0:
                    high = min(high, d/c)
                elif c < 0:
                    low = max(low, d/c)
                elif d < 0:
                    high = -1.
        if low > high:
            witnesses.append(dict(delay_s=t, unresolved="gain interval lost to rounding"))
            continue
        g = (low+high)/2
        residual = abs(g*value-target)+g*margin+tail
        witnesses.append(dict(delay_s=t, gain=float(g), worst_m=residual.tolist(),
                              within=bool(np.all(residual <= tolerance))))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--p", type=int, default=5)
    parser.add_argument("--count", type=int, default=128)
    parser.add_argument("--per-ms", type=int, default=100)
    parser.add_argument("--tolerance", type=float, default=1e-8)
    parser.add_argument("--offset", type=float, default=.03707)
    parser.add_argument("--gain", nargs=2, type=float, default=[.99, 1.01])
    parser.add_argument("--shifts", nargs="+", type=float, default=[])
    parser.add_argument("--iterations", type=int)
    args = vars(parser.parse_args())
    try:
        result = study(**args)
    except (ValueError, ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
        result = dict(args, unresolved=str(exc))
    print(json.dumps(result, allow_nan=False))
