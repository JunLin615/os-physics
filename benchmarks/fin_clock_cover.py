"""Enclose decimal and binary clock limits and avoid gaps between siblings."""
from fractions import Fraction as Q

import numpy as np

from benchmarks.fin_clock_lp import _round


def _bounds():
    for lo, hi in ((".10", ".14"), ("0", "40"), ("-.5", ".5")):
        yield (Q(lo), Q(float(lo))), (Q(hi), Q(float(hi)))


def feasible(point):
    """Round inwards so a trial belongs to both versions of the domain."""
    return np.array([np.clip(x, _round(max(lo), 1), _round(min(hi), -1))
                     for x, (lo, hi) in zip(point, _bounds(), strict=True)])


def _cover(a, b):
    centre = float((a+b)/2)
    return centre, _round(max(Q(centre)-a, b-Q(centre)), 1)


def root():
    """Round outwards for necessary conditions on the whole closed domain."""
    return np.array([_cover(min(lo), max(hi)) for lo, hi in _bounds()]).T.copy()


def children(centre, radius, axis):
    c, r = Q(centre[axis]), Q(radius[axis])
    for lo, hi in ((c-r, c), (c, c+r)):
        x, half = centre.copy(), radius.copy()
        x[axis], half[axis] = _cover(lo, hi)
        if half[axis] >= radius[axis]:
            raise ArithmeticError("timing box too narrow to bisect")
        yield x, half


def audit_cover(result):
    """Check a saved exclude() traversal. Assume the per-box LP brackets."""
    from collections import deque

    order = result.get("order", "depth")
    if order not in ("depth", "breadth"):
        raise ValueError("unknown timing box order")
    expected = deque([[(min(lo), max(hi)) for lo, hi in _bounds()]])
    limit = Q(result["limit_uK"])
    if limit < 1:
        raise ValueError("limit below nominal tolerance")
    excluded = []

    def verify(centre, radius, required):
        if len(centre) != 3 or len(radius) != 3:
            raise ValueError("require three timing coordinates")
        box = [(Q(c)-Q(r), Q(c)+Q(r)) for c, r in zip(centre, radius)]
        if any(a > lo or b < hi for (a, b), (lo, hi) in zip(box, required)):
            raise ValueError("gap in timing coverage")
        return box

    for row in result["audits"]:
        if not expected:
            raise ValueError("unexpected visit after completed timing cover")
        required = expected.pop() if order == "depth" else expected.popleft()
        c, r = row["centre"], row["half_width"]
        box = verify(c, r, required)
        if "parts" in row or "full_simplex" in row:
            from benchmarks.fin_clock_partition import summarize
            summary = summarize(row.get("parts", []))
            if any(row[k] != v for k, v in summary.items()):
                raise ValueError("incorrect corner partition summary")
        lower = Q(row["lower_uK"])
        if not 0 <= lower <= Q(row["upper_uK"]):
            raise ValueError("invalid timing LP bracket")
        if lower > limit+Q(1, 10**6):
            excluded.append(row["lower_uK"])
            continue
        # Only axis selection uses binary weights. Require exact coverage
        # on both sides of the stored centre, even after outward rounding.
        axis = max(range(3), key=lambda j: r[j]*(1., .00035, .15)[j])
        a, b = box[axis]
        for interval in ((a, Q(c[axis])), (Q(c[axis]), b)):
            child = box.copy()
            child[axis] = interval
            expected.append(child)
    if (len(result["audits"]) != result["visited"] or len(excluded) != result["excluded"]
            or len(expected) != result["pending"] or len(expected) != len(result["remaining"])
            or min(excluded, default=None) != result["smallest_excluded_lp_uK"]):
        raise ValueError("inconsistent timing cover summary")
    pending = [verify(c, r, required)
               for (c, r), required in zip(result["remaining"], expected, strict=True)]
    bounds = [[_round(min(a for a, b in axis), -1), _round(max(b for a, b in axis), 1)]
              for axis in zip(*pending, strict=True)]
    return dict(covered=True, all_excluded=not expected, pending=len(expected),
                pending_delay_s_ppm_shift_s=bounds)
