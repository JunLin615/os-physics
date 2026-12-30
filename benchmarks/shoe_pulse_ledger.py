"""Attribute pulse and inheritance exclusions to overlapping stroke prefixes."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_chain_heat import cover
from .shoe_deposit_moments import replay
from .shoe_partner_contrast import compare
from .shoe_rate_moments import _evaluate


def _amount(value):
    return [_round(value, -1), _round(value)]


def _excluded(status):
    if status in ("unresolved", "rank_deficient"):
        return False
    if status not in ("chain_components", "chain_radius", "outside_initial_cell",
                      "above", "below", "time", "moment", "rate"):
        raise ValueError("unknown pulse status")
    return True


def ledger(records, local, linked, field):
    """Minimum recorded work intersecting every detected contradiction."""
    groups = {}
    for trace in linked["inheritance"]["records"]:
        rows = trace["strokes"]
        intervals = {(r["first"], r["last"]) for r in rows if r["status"] in ("components", "radius")}
        groups[tuple(trace["shoe_yz_m"])] = ([Q()]*len(rows), intervals)
    seen = set()
    for row, isolated, chained in zip(records, local["records"], linked["records"], strict=True):
        if not row["piece"] == isolated["piece"] == chained["piece"] or row["piece"] in seen:
            raise ValueError("distinct ordered piece IDs required")
        seen.add(row["piece"])
        if row["shoe_yz_m"] != chained["shoe_yz_m"]:
            raise ValueError("mismatched material point")
        costs, intervals = groups[tuple(row["shoe_yz_m"])]
        prefix = chained["link"]
        last = prefix["last"]
        costs[last] += Q(row["shoe_J"])+Q(row["platen_J"])
        if _excluded(isolated[field]):
            intervals.add((last, last))
        if _excluded(chained[field]):
            intervals.add((prefix["first"], last))
    details = []
    count = 0
    total = involved = minimum = Q()
    for point, (costs, intervals) in groups.items():
        amount, chosen = cover(intervals, costs)
        hits = {j for a, b in intervals for j in range(a, b+1)}
        total += sum(costs)
        involved += sum(costs[j] for j in hits)
        minimum += amount
        count += int(cover(intervals, [1]*len(costs))[0])
        details.append(dict(shoe_yz_m=point, intervals=sorted(intervals), minimum_work_choice=chosen))
    return dict(total_J=_amount(total), union_J=_amount(involved), minimum_J=_amount(minimum),
                minimum_strokes=count, records=details)


def audit(report, motion):
    return _summary(report, motion, replay(report, motion))


def _summary(report, motion, capture):
    fixed = _evaluate(report, motion, capture)
    local = _evaluate(report, motion, capture, rounded_shear=True)
    linked = _evaluate(report, motion, capture, inherit=True)
    records = report["history"][-1]["capacity_audit"]["records"]
    budgets = {k: ledger(records, local, linked, k) for k in ("exact", "rounded", "free_offset")}
    return dict(fixed=fixed, local=local, linked=linked, budgets=budgets)


def study(reference, trial, before, after):
    compare(reference, trial)
    return dict(reference=audit(reference, before), trial=audit(trial, after))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    print(json.dumps(study(**{k: loads(p.read_text()) for k, p in vars(parser.parse_args()).items()}),
                     allow_nan=False))
