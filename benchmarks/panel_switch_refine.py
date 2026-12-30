"""Bisect unresolved jump-time boxes while preserving the original probe models."""
import argparse
from functools import lru_cache
from itertools import product
import json

from .panel_followup import direct_rise, inputs
from .panel_switch_bins import relaxation, study


def refine(record, cap, levels, budget):
    if type(levels) is not int or levels < 0 or type(budget) is not int or budget < 1:
        raise ValueError("use nonnegative levels and a positive child budget")
    data, count = record["step_table"], record["gain_changes"]
    fits = record["calibration"]["fits"]
    times = data["times_s"]
    # Rebuild all endpoint data from the same installation. Do not
    # silently mix differently rounded tables or changed model rows.
    original, excluded, failed = inputs(fits, times, data["jump_s"],
                                        data["relative"], data["allowance_K"])
    if original != data or excluded != record["excluded"] or failed != record["unresolved"]:
        raise ValueError("regenerate cooling record under the same model and environment")
    lookup = {f"model_{i}": fit for i, fit in enumerate(fits)}

    @lru_cache(None)
    def step(name, dt):
        return direct_rise(lookup[name], dt)

    @lru_cache(None)
    def delayed(name, j):
        if j in data["jump_s"]:
            return data["models"][name]["delayed_K"][data["jump_s"].index(j)]
        return [step(name, t-j) if t > j else 0. for t in times]

    def table(name, span, cut):
        return dict(data["models"][name], delayed_K=[delayed(name, j) for j in (*span, cut)])

    def split(pair):
        a, b = pair
        m = (a+b)/2
        if not a < m < b:
            raise ArithmeticError("no interior floating time")
        return [[a, m], [m, b]]

    base = list(study(data, count, cap))
    pending = [(r, 0) for r in base if not r.get("separated")]
    separated = len(base)-len(pending)
    remaining, history = [], []
    used = 0
    while pending:
        row, depth = pending.pop()
        if depth >= levels or used+4 > budget:
            reason = "depth" if depth >= levels else "budget"
            remaining.append(dict(row, depth=depth, limit=reason))
            continue
        left, right = row["models"]
        cut = row["off_s"]
        children = []
        try:
            for a, b in product(*map(split, row["jump_s"])):
                used += 1
                x, y = table(left, a, cut), table(right, b, cut)
                result = relaxation(x, y, 0, 0, 2, data["relative"], data["allowance_K"], cap=cap)
                children.append(dict(models=[left, right], off_s=cut, jump_s=[a, b], **result))
        except (ArithmeticError, ValueError) as exc:
            remaining.append(dict(row, depth=depth, limit=str(exc)))
            continue
        history.append(dict(parent=row, children=children, depth=depth))
        for child in children:
            if child.get("separated"):
                separated += 1
            else:
                pending.append((child, depth+1))
    return dict(cap=cap, initial=base, excluded=excluded, calibration_failures=failed,
                children_attempted=used, history=history, separated_leaves=separated,
                remaining=remaining, evaluated_columns=delayed.cache_info().currsize)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", help="panel_cooling JSON including calibration")
    parser.add_argument("--levels", type=int, default=2)
    parser.add_argument("--budget", type=int, default=400)
    parser.add_argument("--cap", type=float, default=.01)
    args = parser.parse_args()
    with open(args.file, encoding="utf8") as stream:
        report = json.load(stream)
    print(json.dumps(refine(report, args.cap, args.levels, args.budget), allow_nan=False))
