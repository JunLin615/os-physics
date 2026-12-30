"""Spend a model-specific step error budget on a clocked pulse contrast."""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
import json
import math

from os_physics.panel_partition import _range
from .panel_clock import error, gains, minimum, section


def discrepancy(x, y):
    """Largest step discrepancy with location and both calibration offset intervals."""
    if any(x[k] != y[k] for k in ("jumps", "lags", "cuts")):
        raise ValueError("require identical timing vertices")
    peak, witness = F(-1), None
    for i, (a, b) in enumerate(zip(x["rows"], y["rows"], strict=True)):
        for key in ("full", "jump", "stop"):
            left, right = ([a[key]], [b[key]]) if key == "full" else (a[key], b[key])
            for j, (u, v) in enumerate(zip(left, right, strict=True)):
                for k, (p, q) in enumerate(zip(u, v, strict=True)):
                    delta = abs(F(p)-F(q))
                    if delta > peak:
                        peak = delta
                        witness = dict(lag=i, kind=key, delay=j, reading=k, values_K=[p, q])
    if witness is None:
        raise ValueError("empty steps")
    bias = [min(x["bias_K"][0], y["bias_K"][0]), max(x["bias_K"][1], y["bias_K"][1])]
    return dict(radius_K=_range([peak])[1], witness=witness, bias_K=bias)


def verify(x, y, row, settings, radii):
    if "weights" not in row:
        return dict(unresolved=row.get("unresolved", "missing contrast"))
    w = list(map(F, row["weights"]))
    norm = sum(map(abs, w))
    if not norm:
        return dict(unresolved="zero contrast")
    q = F(row["clock_K_s"])
    relative, cap = settings["relative"], settings["cap"]
    corners = gains(relative, cap)
    gap = minimum(x, corners, w, q)+minimum(y, corners, [-v for v in w], -q)
    thermal = sum(max(error(d, i, relative, cap) for i in range(len(d["cuts"])-1))
                  for d in (x, y))
    # a + abs(b-a) + b = 2 max(a,b) for nonnegative heater gains.
    cost = 2*(1+F(relative))*sum(map(F, radii))
    margin = ((gap-2*abs(q)*F(settings["clock_s"]))/norm-thermal
              -2*F(settings["allowance_K"])-cost)
    return dict(lower_gap_K=_range([margin]), step_cost_K=_range([cost]), separated=margin > 0)


def study(left, right):
    if any(not 0 <= left[key] < math.inf for key in ("allowance_K", "clock_s")):
        raise ValueError("check allowances")
    for name in ("observations_K", "calibration_allowance_K", "times_s", "jump_edges_s",
                 "cells", "excluded", "clock_s", "cap", "relative", "allowance_K"):
        if left[name] != right[name]:
            raise ValueError(f"mismatch in {name}")
    for x, y in zip(left["hypotheses"], right["hypotheses"], strict=True):
        if any(x[k] != y[k] for k in ("wire_J_K", "depth_contrast", "lag_s")):
            raise ValueError("mismatched model identities")
    keys = set(range(len(left["hypotheses"])))-set(left["excluded"])
    if len(keys) < 2 or any(d["failed"] or set(map(int, d["tables"])) != keys
                            for d in (left, right)):
        raise ValueError("require matching complete calibrations and competing hypotheses")
    budgets = {i: discrepancy(left["tables"][str(i)], right["tables"][str(i)]) for i in sorted(keys)}
    bins = range(len(left["jump_edges_s"])-1)
    required = {(a, b, i, j) for a, b in combinations(sorted(keys), 2)
                for i, j in product(bins, repeat=2)}
    checks = []
    for row in left["checks"]:
        a, b = row["models"]
        i, j = row["bins"]
        if (a, b, i, j) not in required:
            raise ValueError("unexpected or repeated check")
        required.remove((a, b, i, j))

        def extract(model, index):
            data = section(left["tables"][str(model)], index, left["cells"])
            return dict(data, bias_K=budgets[model]["bias_K"])

        result = verify(extract(a, i), extract(b, j), row, left,
                        [budgets[k]["radius_K"] for k in (a, b)])
        checks.append(dict(models=[a, b], bins=[i, j], **result))
    if required:
        raise ValueError("missing checks")
    return dict(budgets=budgets, checks=checks,
                remaining=[i for i, r in enumerate(checks) if not r.get("separated")])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("center", help="panel_clock JSON providing the step centers and contrasts")
    p.add_argument("comparison", help="second panel_clock JSON at the same settings")
    args = p.parse_args()
    with open(args.center, encoding="utf8") as x, open(args.comparison, encoding="utf8") as y:
        print(json.dumps(study(json.load(x), json.load(y)), allow_nan=False))
