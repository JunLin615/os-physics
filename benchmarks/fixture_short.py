"""Prefix exposure limits on piecewise-linear synthetic fixture histories."""
import argparse
from fractions import Fraction
import json
import math
import sys


def _bound(x, side):
    y = float(x)
    return math.nextafter(y, side*math.inf) if side*(x-Fraction(y)) > 0 else y


def durations(history, limit_nrad):
    """Locate positive end times with mean signed tilt equal to the limit.

    The shutter starts at zero. Rational arithmetic refers to the supplied
    binary64 samples only. Split the integrated excess at each stationary
    point so same-sign end values cannot conceal a pair of crossings.
    """
    times = [float(r["time_s"]) for r in history]
    angles = [float(r["tilt_nrad"]) for r in history]
    if (len(times) < 2 or times[0] != 0. or not math.isfinite(limit_nrad)
            or not all(map(math.isfinite, times+angles))
            or any(a >= b for a, b in zip(times, times[1:]))):
        raise ValueError("expected finite samples at increasing times starting at zero")
    times = list(map(Fraction, times))
    excess = [Fraction(a)-Fraction(float(limit_nrad)) for a in angles]
    roots, flat = [], []
    area = Fraction(0)
    for t, end, a, b in zip(times, times[1:], excess, excess[1:]):
        h = end-t

        def integral(x):
            return area+x*(a+(b-a)*x/(2*h))

        if area == a == b == 0:
            if flat and flat[-1][1] == t:
                flat[-1][1] = end
            else:
                if roots and roots[-1] == (t, t):
                    roots.pop()
                flat.append([t, end])
            continue
        cuts = [Fraction(0), h]
        if a*b < 0:
            cuts.insert(1, h*a/(a-b))
        for left, right in zip(cuts, cuts[1:]):
            f, g = integral(left), integral(right)
            if g == 0:
                roots.append((t+right, t+right))
            elif f*g < 0:
                for _ in range(64):
                    mid = (left+right)/2
                    v = integral(mid)
                    if v == 0:
                        left = right = mid
                        break
                    if v*f < 0:
                        right = mid
                    else:
                        left = mid
                roots.append((t+left, t+right))
        area = integral(h)
    return dict(root_brackets_s=[[_bound(l, -1), _bound(r, 1)] for l, r in roots],
                equal_intervals_s=[[float(l), float(r)] for l, r in flat],
                final_margin_nrad=float(area/times[-1]))


def summarize(run, limit_nrad=20.):
    """Preserve failed runs. Never extrapolate missing exposure."""
    out = {k: run[k] for k in ("thermal", "mechanical", "reverse_z", "mass", "steps",
                               "duration_s", "integrator", "frozen", "unresolved",
                               "failed_step", "simpson_nrad") if k in run}
    if "unresolved" in out:
        return out
    history = run["history"]
    out.update(limit_nrad=limit_nrad, initial_nrad=history[0]["tilt_nrad"],
               all_samples=durations(history, limit_nrad))
    if len(history) >= 3 and len(history) % 2 == 1:
        out["alternate_samples"] = durations(history[::2], limit_nrad)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit-nrad", type=float, default=20.)
    args = parser.parse_args()
    for line in sys.stdin:
        print(json.dumps(summarize(json.loads(line), args.limit_nrad), allow_nan=False))
