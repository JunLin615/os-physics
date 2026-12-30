"""Compare re-clipped optical loads on identical accepted photothermal clocks."""
import argparse
import json

import numpy as np

from .feedback_solid_dual_clip import paired
from .feedback_solid_shared_start import graded_prism, study
from .feedback_solid_trace_growth import rates


def compare(a, b):
    if "unresolved" in a or "unresolved" in b:
        return dict(unresolved="incomplete trajectory")
    if a["times_s"] != b["times_s"]:
        return dict(unresolved="different accepted times")
    delta = np.subtract(b["midpoint_K"], a["midpoint_K"])
    index = int(abs(delta).argmax())
    result = dict(peak_time_s=a["times_s"][index], peak_signed_K=float(delta[index]),
                  midpoint_delta_K=delta.tolist(), final_max_K=float(abs(np.subtract(
                      b["free_rises_K"], a["free_rises_K"])).max()))
    if len(a["matches"]) != 1 or len(b["matches"]) != 1:
        result["selection_unresolved"] = "no unique terminal match in at least one run"
    return result


def sweep(n=2, depth=1, blocks=4, **kwargs):
    runs = {}
    for order in (2, "symmetric5", 4):
        key = str(order)
        try:
            runs[key] = study(n=n, depth=depth, blocks=blocks, order=order, levels=0, **kwargs)
        except (ValueError, ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
            runs[key] = dict(unresolved=str(exc))
    for run in runs.values():
        if "unresolved" not in run:
            try:
                case = graded_prism(n, depth, 1., run["vertical"])
                run["growth"] = rates(run, case=case, lighting=paired(case))
            except (ValueError, ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
                run["growth"] = dict(unresolved=str(exc))
    pairs = {}
    for left, right in (("2", "symmetric5"), ("symmetric5", "4"), ("2", "4")):
        a, b = runs[left], runs[right]
        key = right+"-"+left
        if "unresolved" in a or "unresolved" in b or a["free_nodes"] != b["free_nodes"]:
            pairs[key] = dict(unresolved="missing or different mesh")
        else:
            pairs[key] = [compare(x, y) for x, y in zip(a["paths"], b["paths"], strict=True)]
    return dict(n=n, depth=depth, blocks=blocks, runs=runs, comparisons=pairs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--depth", type=int, default=1)
    parser.add_argument("--blocks", type=int, default=4)
    parser.add_argument("--duration", type=float, default=.0001)
    parser.add_argument("--watts", type=float, default=2.8)
    args = parser.parse_args()
    print(json.dumps(sweep(**vars(args)), allow_nan=False))
