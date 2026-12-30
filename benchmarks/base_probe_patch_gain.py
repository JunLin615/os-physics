"""Fit both delayed Ritz windows to one synthetic Q2 observation with shared gain."""
import argparse
import json

import numpy as np

from .base_probe_patch_bias import traces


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


def study(n=4, p=5, count=128, per_ms=100, gain=(.99, 1.01), tolerance=1e-8, offset=.03707, shifts=()):
    if not 0 < gain[0] <= gain[1] < np.inf or not 0 <= tolerance < np.inf:
        raise ValueError("positive gain and finite nonnegative tolerance required")
    q, offsets, ritz, margin = traces(n, p, count, per_ms)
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
    args = vars(parser.parse_args())
    try:
        result = study(**args)
    except (ValueError, ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
        result = dict(args, unresolved=str(exc))
    print(json.dumps(result, allow_nan=False))
