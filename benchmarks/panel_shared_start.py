"""Cover one common timing shift across a sequence of probe exposures."""
import argparse
from fractions import Fraction as F
import json
import math

from os_physics.panel_partition import _range
from .panel_variable_windows import study as windows, synthetic


def shifted(record, lo, hi):
    """Round outwards only. An independently chosen set of starts need not transfer."""
    ranges = []
    for (a, b), width in record["windows_s"]:
        if not a == b or not width[0] == width[1]:
            raise ValueError("use fixed nominal starts and durations before adding a common shift")
        ranges.append([_range([F(a)+lo, F(a)+hi]), width])
    return dict(record, windows_s=ranges)


def study(record, mean_s, spread_s, weight, shifts=(-.0002, .0002), levels=10):
    lo, hi = shifts
    if (type(levels) is not int or levels < 0 or not -math.inf < lo <= hi < math.inf):
        raise ValueError("ordered finite shifts and nonnegative depth required")
    pending = [(F(lo), F(hi), 0)]
    excluded = [0]*(levels+1)
    retained = []

    def check(a, b):
        return windows(shifted(record, a, b), mean_s, spread_s, weight)["full"]

    while pending:
        a, b, depth = pending.pop()
        row = check(a, b)
        if row["excluded"]:
            excluded[depth] += 1
            continue
        interval = dict(shift_s=list(map(str, (a, b))), depth=depth)
        if "witness" in row:
            retained.append(dict(interval, uniform=row["witness"]))
        elif depth < levels and a < b:
            mid = (a+b)/2
            pending.extend([(mid, b, depth+1), (a, mid, depth+1)])
        else:
            # Only a uniform result on an outward-rounded point interval
            # certifies one shared time. Ignore independent adjustable fits.
            points = []
            for t in sorted({a, (a+b)/2, b}):
                result = check(t, t)
                if "witness" in result:
                    points.append(dict(shift_s=str(t), **result["witness"]))
            retained.append(dict(interval, points=points, unresolved=True))
    return dict(mean_s=mean_s, spread_s=spread_s, fast_weight=weight, shifts_s=shifts,
                excluded_by_depth=excluded, excluded=not retained, retained=retained,
                feasible_witness=any("uniform" in r or r.get("points") for r in retained))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--file", help="panel_variable_windows input with degenerate ranges")
    parser.add_argument("--mean-s", nargs="+", type=float, default=[.003, .0031])
    parser.add_argument("--spread-s", type=float, default=.001)
    parser.add_argument("--fast-weight", type=float, default=.75)
    parser.add_argument("--shifts-s", type=float, nargs=2, default=[-.0002, .0002])
    parser.add_argument("--levels", type=int, default=10)
    args = parser.parse_args()
    if args.file:
        with open(args.file, encoding="utf8") as source:
            data = json.load(source)
    else:
        data = synthetic()
    for mean in args.mean_s:
        r = study(data, mean, args.spread_s, args.fast_weight, args.shifts_s, args.levels)
        print(json.dumps(r, allow_nan=False))
