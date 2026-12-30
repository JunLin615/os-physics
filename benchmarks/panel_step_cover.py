"""Cover a continuous two-path step calibration range by adaptive subdivision."""
import argparse
import json

from .panel_probe_step import synthetic
from .panel_step_box import fit, response_box


def cover(record, mean_s, spread_s=(0., .0014), weight=(0., 1.), levels=6):
    """Bisect unresolved rectangles. Only prune on a sufficient test."""
    if type(levels) is not int or levels < 0:
        raise ValueError("need a nonnegative subdivision depth")
    data = record["samples_K"]
    if len(data) < 5:
        raise ValueError("need at least five samples")
    pending = [(spread_s, weight, 0)]
    counts = [0]*(levels+1)
    remaining = []
    while pending:
        d, w, depth = pending.pop()
        rows = response_box(record["period_s"], len(data), mean_s, d, w)
        result = fit(data, record["error_K"], rows)
        if result["excluded"]:
            counts[depth] += 1
            continue
        children = [(da, wa) for da in halves(d) for wa in halves(w)]
        if depth == levels or len(children) == 1 or "witness" in result:
            remaining.append(dict(depth=depth, spread_s=d, fast_weight=w, **result))
            continue
        pending.extend((da, wa, depth+1) for da, wa in children)
    out = dict(mean_s=mean_s, spread_s=spread_s, fast_weight=weight, levels=levels,
               excluded_by_depth=counts, excluded=not remaining, retained=remaining,
               witnesses=sum("witness" in row for row in remaining))
    if remaining:
        out["outer"] = {key: [min(r[key][0] for r in remaining),
                              max(r[key][1] for r in remaining)]
                        for key in ("spread_s", "fast_weight")}
    return out


def halves(pair):
    a, b = pair
    middle = a+(b-a)/2
    return [(a, middle), (middle, b)] if a < middle < b else [pair]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--file", help="panel_probe_step input, default synthetic with 100 µK error")
    p.add_argument("--mean-s", type=float, nargs="+", default=[.003, .0031])
    p.add_argument("--spread-s", type=float, nargs=2, default=[0., .0014])
    p.add_argument("--fast-weight", type=float, nargs=2, default=[0., 1.])
    p.add_argument("--levels", type=int, default=6)
    args = p.parse_args()
    if args.file:
        with open(args.file, encoding="utf8") as source:
            record = json.load(source)
    else:
        record = synthetic(error_K=.0001)
    for mean in args.mean_s:
        r = cover(record, mean, args.spread_s, args.fast_weight, args.levels)
        print(json.dumps(r, allow_nan=False), flush=True)
