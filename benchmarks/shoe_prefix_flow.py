"""Work on the original transport graph involving a contradictory pulse prefix."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.project import loads
from .shoe_deposit_moments import replay
from .shoe_partner_contrast import compare
from .shoe_pulse_ledger import _amount, _summary
from .shoe_unmatched import audit
from .shoe_work_rates import profile


def selected(side, rows, summary, policy):
    budget = summary["budgets"][policy]
    intervals = {tuple(r["shoe_yz_m"]): r["intervals"] for r in budget["records"]}
    flags = set()
    amount = Q()
    for row, detail in zip(rows, summary["linked"]["records"], strict=True):
        if row["piece"] != detail["piece"] or row["shoe_yz_m"] != detail["shoe_yz_m"]:
            raise ValueError("misaligned pulse prefix")
        index = detail["link"]["last"]
        if any(a <= index <= b for a, b in intervals[tuple(row["shoe_yz_m"])]):
            flags.add((side, row["piece"]))
            amount += Q(row["shoe_J"])+Q(row["platen_J"])
    if _amount(amount) != budget["union_J"]:
        raise ArithmeticError("prefix work mismatch")
    return flags


def study(reference, trial, before, after, *, tolerance_fm=(1000, 1), direct_depth=None):
    compare(reference, trial)
    if not tolerance_fm or any(type(t) is not int or t < 0 for t in tolerance_fm):
        raise ValueError("nonnegative integer tolerances in fm required")
    if direct_depth is not None and (type(direct_depth) is not int or direct_depth < 0):
        raise ValueError("nonnegative integer depth required")
    runs = []
    summaries = []
    flags = {"rounded": set(), "free_offset": set()}
    for side, (report, motion) in enumerate(((reference, before), (trial, after))):
        capture = replay(report, motion)
        summary = _summary(report, motion, capture)
        summaries.append(summary)
        rows = []
        records = report["history"][-1]["capacity_audit"]["records"]
        for row, pulse in zip(records, capture, strict=True):
            rate, status = profile(row, 8)
            rows.append(dict(row, rate=rate, status=status, bary=pulse["bary"]))
        runs.append(rows)
        for policy, ids in flags.items():
            ids.update(selected(side, rows, summary, policy))
    if direct_depth is not None:
        from .shoe_disjoint_flow import bounds
        flags["original"] = {(i, r["piece"]) for i, rows in enumerate(runs)
                             for r in rows if r["status"] != "within"}
        direct = [dict(tolerance_fm=t, **bounds(*runs, Q(t, 10**15), direct_depth, markings=flags))
                  for t in tolerance_fm]
        return dict(reference=summaries[0], trial=summaries[1], direct=direct)
    cases = []
    for t in tolerance_fm:
        modes = {name: audit(*runs, Q(t, 10**15), 6, subdivisions=2, flagged_ids=ids)
                 for name, ids in dict(original=None, **flags).items()}
        if any(row["matched_J"] != modes["original"]["matched_J"] for row in modes.values()):
            raise ArithmeticError("marking records must preserve the relaxed match")
        cases.append(dict(tolerance_fm=t, **modes))
    return dict(reference=summaries[0], trial=summaries[1], cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--tolerance-fm", type=int, nargs="+", default=[1000, 1])
    parser.add_argument("--direct-depth", type=int)
    args = vars(parser.parse_args())
    depth = args.pop("direct_depth")
    tolerances = args.pop("tolerance_fm")
    print(json.dumps(study(**{k: loads(p.read_text()) for k, p in args.items()},
                           tolerance_fm=tolerances, direct_depth=depth), allow_nan=False))
