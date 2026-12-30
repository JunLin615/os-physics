"""Check a heater with a known switch-off and one uncertain gain change."""
import argparse
from itertools import combinations, product
import json
import math

from .panel_followup import inputs
from .panel_many import check


def pulse(model, cut, count):
    """Subtract the post-cut step from both the full and late columns."""
    stopped = model["delayed_K"][cut]
    def subtract(row):
        return [v-u for v, u in zip(row, stopped, strict=True)]
    return dict(step_K=subtract(model["step_K"]),
                delayed_K=[subtract(row) for row in model["delayed_K"][:count]],
                bias_K=model["bias_K"])


def compare(data, cut, count):
    models = {k: pulse(v, cut, count) for k, v in data["models"].items()}
    checks = []
    for x, y in combinations(models, 2):
        for i, j in product(range(count), repeat=2):
            row = check(models[x], models[y], i, j, data["relative"], data["allowance_K"])
            checks.append(dict(models=[x, y], jump_s=[data["jump_s"][i], data["jump_s"][j]],
                               **row))
    hits = [r for r in checks if "first_overlap" in r]
    return dict(off_s=data["jump_s"][cut], checks=checks,
                unresolved=sum("unresolved" in r for r in checks),
                separate=sum(r.get("separate", False) for r in checks),
                smallest_found=min((r["first_overlap"] for r in hits), default=None))


def study(fits, times, jumps, cuts):
    if not cuts or any(not math.isfinite(c) or c <= 0 for c in cuts):
        raise ValueError("use positive finite switch-off times")
    if not jumps or max(jumps) > min(cuts):
        raise ValueError("gain changes must occur by switch-off")
    if not times or len(set(times)) != len(times):
        raise ValueError("give distinct reading times")
    data, excluded, unresolved = inputs(fits, sorted(times), jumps+cuts)
    # The final columns of the step table are switch-off responses,
    # not additional possible gain changes.
    reports = [compare(data, cut, len(jumps)) for cut in range(len(jumps), len(jumps)+len(cuts))]
    return dict(step_table=data, gain_changes=len(jumps), excluded=excluded,
                unresolved=unresolved, reports=reports)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", help="one JSON result from panel_mismatch")
    parser.add_argument("--times", type=float, nargs="+", default=[.001, .003, .005, .01, .02, .1])
    parser.add_argument("--jumps", type=float, nargs="+", default=[.004, .005, .02])
    parser.add_argument("--cuts", type=float, nargs="+", default=[.02, .05, .1])
    args = parser.parse_args()
    with open(args.record, encoding="utf8") as stream:
        record = json.load(stream)
    result = study(record["fits"], args.times, args.jumps, args.cuts)
    result["calibration"] = record
    print(json.dumps(result, allow_nan=False))
