"""Keep a common heater cutoff across readings by subdividing its uncertainty."""
import argparse
from functools import lru_cache
from itertools import product
import json

from .panel_followup import direct_rise
from .panel_jitter import study
from .panel_switch_bins import relaxation


def refine(fits, names, times, spans, off, *, jitter, lag=0., cap=.01, levels=6, budget=400):
    if type(levels) is not int or levels < 0 or type(budget) is not int or budget < 1:
        raise ValueError("use nonnegative levels and positive box budget")
    initial = study(fits, names, times, spans, off, jitter=jitter, lag=lag, cap=cap)
    lookup = {f"model_{i}": fit for i, fit in enumerate(fits)}

    @lru_cache(None)
    def sample(k, cut, slow):
        # Slowest readout and latest cutoff minimize the subtracted step.
        row = initial["endpoints"][k][-1 if slow else 0]
        if cut == row["off_s"]:
            return row
        fit = dict(lookup[names[k]], lag_s=row["lag_s"])
        stop = [direct_rise(fit, t-cut) if t > cut else 0. for t in times]
        return dict(row, off_s=cut, delayed_K=row["delayed_K"][:2]+[stop])

    def bounds(k, a, b):
        return dict(sample(k, b, True), upper_K=sample(k, a, False))

    pending = [(0, [[off-jitter, off+jitter]]*2)]
    records = []
    while pending and len(records) < budget:
        depth, pair = pending.pop()
        row = dict(depth=depth, cutoff_s=pair)
        records.append(row)
        try:
            x, y = [bounds(k, *span) for k, span in enumerate(pair)]
            row.update(relaxation(x, y, 0, 0, 2, initial["relative"], initial["allowance_K"], cap=cap))
        except (ArithmeticError, ValueError) as exc:
            row["unresolved"] = str(exc)
        if row.get("separated"):
            continue
        if depth == levels:
            row["limit"] = "levels"
            continue
        halves = []
        for a, b in pair:
            mid = a+(b-a)/2
            if not a < mid < b:
                row["limit"] = "no interior cutoff"
                break
            halves.append([[a, mid], [mid, b]])
        else:
            pending.extend((depth+1, child) for child in product(*halves))
            row["split"] = True
    remaining = [dict(depth=d, cutoff_s=pair, limit="budget") for d, pair in pending]
    remaining.extend(row for row in records if "limit" in row)
    return dict(initial=initial, history=records, remaining=remaining,
                separated_leaves=sum(r.get("separated", False) for r in records),
                separated=not remaining)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", help="panel_mismatch record with the four lag settings")
    p.add_argument("--times", type=float, nargs="+", default=[.005, .01, .02, .05, .052, .055, .06, .1])
    p.add_argument("--jitter", type=float, default=.00005)
    p.add_argument("--lag", type=float, default=0.)
    p.add_argument("--levels", type=int, default=6)
    p.add_argument("--budget", type=int, default=400)
    args = p.parse_args()
    with open(args.file, encoding="utf8") as stream:
        cal = json.load(stream)
    report = refine(cal["fits"], ["model_32", "model_35"], args.times,
                    [[.0125, .015], [.0075, .01]], .05, jitter=args.jitter,
                    lag=args.lag, levels=args.levels, budget=args.budget)
    print(json.dumps(report, allow_nan=False))
