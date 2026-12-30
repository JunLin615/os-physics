"""Which fraction of the detector belongs in the outer half to exceed a rise?"""
import argparse
from fractions import Fraction as F
import json
import math

from os_physics.panel_partition import _range
from os_physics.probe_step import solve
from .probe_lag_cover import request
from .probe_lag_transfer import transfer


def crossing(inner, outer, limit):
    """Necessary bracket for the crossing of a strictly increasing affine reading."""
    a, b = map(F, inner)
    c, d = map(F, outer)
    target = F(limit)
    if not a <= b < c <= d:
        return dict(unresolved="positive depth slope not separated")
    if target < a:
        return dict(above_everywhere=True)
    if target > d:
        return dict(below_everywhere=True)
    low = max(F(0), (target-b)/(d-b))
    high = min(F(1), (target-a)/(c-a))
    return dict(possible_weight=_range([low, high]), guaranteed_crossing=b <= target <= c)


def study(cover, limit=.4772665, denominator=64, axial=512, transverse=64):
    if not math.isfinite(limit):
        raise ValueError("expected finite rise limit")
    endpoints = [transfer(cover, denominator, w, axial, transverse) for w in (0., 1.)]
    inner, outer = [e["retained"] for e in endpoints]
    rows = []
    for left, right in zip(inner, outer, strict=True):
        if left["lag_scales"] != right["lag_scales"] or left["state"] != right["state"]:
            raise ValueError("mismatched calibration leaves")
        a, b = left["joint_K"], right["joint_K"]
        rows.append(dict(lag_scales=left["lag_scales"], state=left["state"],
                         inner_K=a, outer_K=b, **crossing(a, b, limit)))
    report = dict(limit_K=limit, leaves=rows,
                  endpoint_order_reversals=[e["endpoint_order_reversals"] for e in endpoints])
    if not rows or any("unresolved" in row for row in rows):
        return dict(report, unresolved="empty calibration or uncertain depth ordering")
    intervals = [row["possible_weight"] for row in rows if "possible_weight" in row]
    if intervals:
        report["crossing_hull"] = [min(a for a, _ in intervals), max(b for _, b in intervals)]
    report["all_straddle"] = all(row.get("guaranteed_crossing", False) for row in rows)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels", type=int, default=6)
    parser.add_argument("--limit", type=float, default=.4772665)
    parser.add_argument("--denominator", type=int, default=64)
    parser.add_argument("--axial", type=int, default=512)
    parser.add_argument("--transverse", type=int, default=64)
    args = vars(parser.parse_args())
    print(json.dumps(study(solve(request(args.pop("levels"))), **args), allow_nan=False))
