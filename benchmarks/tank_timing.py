"""Design paired calorimeter checks with a shared trigger and bounded meter errors."""
import argparse
from itertools import combinations
import json
from math import isfinite

from .tank_design import scenarios


def feasible(records, checked, *, delay_s=.5, bias_W=.1, noise_W=.02, tolerance_W=.06):
    """All common delay intervals allowing a miss, split by sign."""
    if not 0 <= delay_s <= 1 or not all(isfinite(v) and v >= 0 for v in
                                        (bias_W, noise_W, tolerance_W)):
        raise ValueError("delay bound in [0,1] s and finite nonnegative power bounds required")
    radius = noise_W+tolerance_W
    intervals = []
    for sign in (-1, 1):
        low, high = 0., delay_s
        for key in ("total_delta_W", "wall_delta_W"):
            delta = records[key]
            # Each (a,b,r) constrains one meter zero to a+b*abs(delay) +/- r.
            limits = [(0., 0., bias_W)]
            for k in checked:
                other = delta[k+sign] if 0 <= k+sign < len(delta) else 0.
                limits.append((-delta[k], delta[k]-other, radius))
            # Intervals have a common point iff each pair overlaps.
            for (a,b,r), (c,d,s) in combinations(limits, 2):
                slope = b-d
                if slope == 0:
                    if abs(a-c) > r+s:
                        high = -1.
                    continue
                bounds = sorted(((c-a-r-s)/slope, (c-a+r+s)/slope))
                low, high = max(low, bounds[0]), min(high, bounds[1])
        if low <= high:
            intervals.append(sorted((sign*low, sign*high)))
    return intervals


def designs(existing, active, records, budget=2, **settings):
    candidates = sorted(set(active)-set(existing))
    if type(budget) is not int or not 0 <= budget <= len(candidates):
        raise ValueError("invalid check budget")
    rows = []
    for added in combinations(candidates, budget):
        checked = sorted(set(existing).union(added))
        windows = [feasible(row, checked, **settings) for row in records]
        missed = [i for i, values in enumerate(windows) if values]
        worst = max((abs(records[i]["export_delta_J"]) for i in missed), default=0.)
        rows.append(dict(added=list(added), missed=missed, worst_abs_J=worst,
                         delay_ranges_s=[windows[i] for i in missed]))
    return sorted(rows, key=lambda row: (row["worst_abs_J"], len(row["missed"]), row["added"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--budget", type=int, default=2)
    for name, default in (("delay-s", .5), ("bias-W", .1), ("noise-W", .02), ("tolerance-W", .06)):
        parser.add_argument("--"+name, type=float, default=default)
    parser.add_argument("--all-intervals", action="store_true")
    args = vars(parser.parse_args())
    existing, active, records = scenarios()
    try:
        eligible = range(16) if args["all_intervals"] else active
        settings = {k: v for k, v in args.items() if k != "all_intervals"}
        result = designs(existing, eligible, records, **settings)
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps(dict(settings=args, records=records, designs=result), allow_nan=False))
