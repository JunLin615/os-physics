"""Locate all possible zeros of a fixed-width fixture exposure contrast."""
import argparse
from fractions import Fraction as F
import json

from os_physics.panel_partition import _range
from .fixture_gate import CONTRASTS, _controls, _segments


def locate(traces, first_s, last_s, width_s, *, contrast="interaction",
           tolerance_s=1.e-12, budget=256):
    """Use Bernstein sign variations on each open trigger segment, retaining knot zeros."""
    first, last, width, tol = map(F, (first_s, last_s, width_s, tolerance_s))
    if not first < last or width <= 0 or tol <= 0 or type(budget) is not int or budget < 0:
        raise ValueError("check triggers, width, positive time tolerance and subdivision budget")
    cuts, mean = _segments(traces, first, last, width, contrast)
    pending = list(zip(cuts, cuts[1:]))
    points = {t for t in cuts if mean(t) == 0}
    rows, flat = [], []
    splits = 0

    def record(a, b, kind, **details):
        rows.append(dict(trigger_s=_range([a, b]), exact_s=[str(a), str(b)], kind=kind, **details))

    while pending:
        a, b = pending.pop()
        controls = _controls(a, b, mean)
        signs = [1 if x > 0 else -1 for x in controls if x]
        if not signs:
            flat.append((a, b))
            record(a, b, "zero_interval")
            continue
        changes = sum(x != y for x, y in zip(signs, signs[1:]))
        if not changes:
            continue
        if b-a <= tol or splits >= budget:
            kind = "crossing" if changes == 1 and b-a <= tol else "unresolved"
            record(a, b, kind, variations=changes, interior_signs=[signs[0], signs[-1]])
            continue
        mid = (a+b)/2
        if not mean(mid):
            points.add(mid)
        pending.extend([(a, mid), (mid, b)])
        splits += 1
    for t in points:
        if not any(a <= t <= b for a, b in flat):
            record(t, t, "exact_zero")
    rows.sort(key=lambda row: F(row["exact_s"][0]))
    endpoint_signs = [(v > 0)-(v < 0) for v in (mean(first), mean(last))]
    out = dict(endpoint_signs=endpoint_signs, first_s=first_s, last_s=last_s, width_s=width_s, contrast=contrast,
               tolerance_s=tolerance_s, budget=budget, splits=splits, zeros=rows)
    if any(row["kind"] == "unresolved" for row in rows):
        out["unresolved"] = "possible multiple zeros or exhausted subdivision budget"
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file")
    for key in ("first_s", "last_s", "width_s"):
        parser.add_argument(key, type=float)
    parser.add_argument("--contrast", choices=CONTRASTS, default="interaction")
    parser.add_argument("--tolerance-s", type=float, default=1.e-12)
    parser.add_argument("--budget", type=int, default=256)
    args = vars(parser.parse_args())
    with open(args.pop("file"), encoding="utf8") as source:
        run = json.load(source)
    result = (dict(unresolved=run["unresolved"]) if "unresolved" in run
              else locate(run["angle_traces"], **args))
    print(json.dumps(result, allow_nan=False))
