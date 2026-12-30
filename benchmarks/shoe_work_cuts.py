"""Bound matched work with event-time witnesses on shared material supports."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.project import loads
from .shoe_deposit_moments import replay
from .shoe_partner_contrast import compare
from .shoe_work_overlap import overlap


def tail(interval, cut, inclusive):
    """Outer bounds for the fraction after a cut, including one-sided limits."""
    a, lo, hi, b = interval
    if not a <= lo <= hi <= b:
        raise ValueError("mean outside support")
    if cut < a or (cut == a and inclusive):
        return Q(1), Q(1)
    if cut > b or (cut == b and not inclusive):
        return Q(), Q()
    # At a support endpoint, an equal mean forces a point mass.
    if cut == a and hi == a:
        return Q(), Q()
    if cut == b and lo == b:
        return Q(1), Q(1)
    low = Q() if lo <= cut else (lo-cut)/(b-cut)
    high = Q(1) if hi >= cut else (hi-a)/(cut-a)
    return low, high


def group(left, right):
    """Pairs of (capacity record, local mean interval), at one point and bin."""
    values = []
    for side, rows in enumerate((left, right)):
        for row, times in rows:
            a, b = map(Q, row["fraction"])
            lo, hi = (a+(b-a)*Q(t) for t in times)
            values.append((side, Q(row["shoe_J"])+Q(row["platen_J"]), (a, lo, hi, b)))
    total = [sum((v for s, v, _ in values if s == i), Q()) for i in (0, 1)]
    common = overlap([r for r, _ in left], [r for r, _ in right])["common_J"]
    limit, witness = common, None
    for cut in sorted({t for _, _, interval in values for t in interval}):
        for inclusive in (False, True):
            delta = [Q(), Q()]
            for side, value, interval in values:
                low, high = tail(interval, cut, inclusive)
                delta[side] += value*low
                delta[1-side] -= value*high
            for i, excess in enumerate(delta):
                if total[i]-excess < limit:
                    limit = total[i]-excess
                    witness = dict(cut=str(cut), inclusive=inclusive,
                                   side=("reference", "trial")[i], excess_J=excess)
    return dict(closed_J=common, upper_J=limit, witness=witness,
                reference_only_lower_J=total[0]-limit, trial_only_lower_J=total[1]-limit)


def study(reference, trial, before, after):
    compare(reference, trial)
    groups = defaultdict(lambda: ([], []))
    for side, (report, motion) in enumerate(((reference, before), (trial, after))):
        records = report["history"][-1]["capacity_audit"]["records"]
        for row, pulse in zip(records, replay(report, motion), strict=True):
            if pulse["steps"] != 4 or pulse["step"] != row["source_bin"]:
                raise ValueError("one contact step per leg required")
            key = row["source_bin"], tuple(row["shoe_yz_m"])
            groups[key][side].append((row, pulse["direction"]["time"]))
    rows = [dict(source_bin=i, shoe_yz_m=yz, **group(*pair))
            for (i, yz), pair in sorted(groups.items())]
    keys = ("closed_J", "upper_J", "reference_only_lower_J", "trial_only_lower_J")
    total = {key: sum(r[key] for r in rows) for key in keys}
    return dict(**total, tightening_J=total["closed_J"]-total["upper_J"],
                tightened=sum(r["witness"] is not None for r in rows), groups=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    print(json.dumps(study(**{k: loads(p.read_text()) for k, p in vars(parser.parse_args()).items()}),
                     default=float, allow_nan=False))
