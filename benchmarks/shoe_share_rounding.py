"""Separate rounded area factors, integrated rate limits and a common heat share."""
import argparse
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_joint_hull import _rounding
from .shoe_partner_common_heat import SHOE_SHARE, stripes
from .shoe_segment_capacity import study as seed
from .shoe_work_rates import profile


def interval(total, shoe, platen):
    """Range of x/(x+y) in a rectangle intersected by a total-energy band."""
    a, b = map(Q, shoe)
    c, d = map(Q, platen)
    total = tuple(map(Q, total))
    if not (0 <= a <= b and 0 <= c <= d and 0 < total[0] <= total[1]):
        raise ValueError("nonnegative shares and a positive total interval required")
    lo, hi = max(total[0], a+c), min(total[1], b+d)
    if lo > hi:
        return None
    # At fixed sum z the minimum is max(a/z,1-d/z), decreasing then
    # increasing. The maximum is min(b/z,1-c/z), increasing then decreasing.
    u, v = [min(hi, max(lo, z)) for z in (a+d, b+c)]
    return max(a/u, 1-d/u), min(b/v, 1-c/v)


def _box(pair):
    return [_round(pair[0], -1), _round(pair[1])]


def _common(rows):
    empty = [i for i, pair in rows if pair is None]
    if empty:
        return dict(empty=empty)
    lo, i = max((p[0], i) for i, p in rows)
    hi, j = min((p[1], i) for i, p in rows)
    if lo > hi:
        return dict(conflict=[i, j], gap=_box((lo-hi, lo-hi)))
    return dict(share=_box((lo, hi)), nominal=lo <= Q(SHOE_SHARE) <= hi)


def summarize(records, areas):
    fixed, varying = [], []
    counts = Counter()
    detail = []
    for row in records:
        key = row["piece"]
        area = areas[tuple(row["shoe_yz_m"])]
        w = row["work_J_m2"]
        s, p = row["shoe_J"], row["platen_J"]
        if min(area, w, s, p) <= 0:
            raise ValueError("positive energies and area required")
        shoe, platen = map(_rounding, (s, p))
        a = Q(area)
        lo, hi = _rounding(w)
        fixed.append((key, interval((a*Q(w), a*Q(w)), shoe, platen)))
        varying.append((key, interval((a*lo, a*hi), shoe, platen)))
        # Original arithmetic rounds the area factors before multiplying
        # by the common work density. Audit those factors separately.
        f, g = (area*x for x in (SHOE_SHARE, 1-SHOE_SHARE))
        if (f*w, g*w) != (s, p):
            raise ValueError("stored heat differs from staged multiplication")
        lower = max(lo, shoe[0]/Q(f), platen[0]/Q(g))
        upper = min(hi, shoe[1]/Q(f), platen[1]/Q(g))
        if not lower <= Q(w) <= upper:
            raise ArithmeticError("recorded work missing from staged cells")
        rate, status = profile(row, 8)
        counts[status] += 1
        cap = sum((b-a)*(u+v)/2 for a, b, u, v in rate)*Q(w)/(Q(s)+Q(p))
        if cap < Q(w):
            detail.append(dict(piece=key, status=status, work_only_excluded=cap < lo,
                               staged_excluded=cap < lower,
                               shortfall_J_m2=_box((lower-cap, lower-cap)) if cap < lower else [0., 0.]))
    if not fixed or len({i for i, _ in fixed}) != len(fixed):
        raise ValueError("expected nonempty unique piece records")
    return dict(pieces=len(fixed), fixed=_common(fixed), varying=_common(varying),
                flags=counts, staged_reproduced=len(fixed), above_rate=len(detail),
                work_only_excluded=sum(d["work_only_excluded"] for d in detail),
                staged_excluded=sum(d["staged_excluded"] for d in detail), records=detail)


def study(rows, report=None):
    yz = np.asarray(rows[0]["yz_m"])
    areas = {tuple(N @ yz[face]): float(area)
             for face, N, area in stripes(rows[0], 2, (1e-5, 2e-5, 3e-5))}
    if report is None:
        return dict(seed=summarize(seed(rows, 2, 1, 2, details=True)["records"], areas))
    return {key: summarize(state["capacity_audit"]["records"], areas)
            for key, state in (("seed", report["baseline"]), ("final", report["history"][-1]))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("motion", type=Path)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    data = loads(args.motion.read_text())
    rows = data if isinstance(data, list) else data["corrected"]
    report = loads(args.report.read_text()) if args.report else None
    print(json.dumps(study(rows, report), allow_nan=False))
