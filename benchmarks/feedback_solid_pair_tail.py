"""Check whether two nearby fixed-power equilibria remain separated under the thermal tail."""
import argparse
import json

import numpy as np

from .feedback_solid_fine import study as nearby
from .feedback_solid_rebalance import balance, kernel, remainder


def study(m, modes, watts=3.995, rises=(17.4, 17.7)):
    result = nearby(m, modes, watts, rises)
    if "unresolved" in result:
        return result
    E = remainder(m, modes, odd_x=False)
    G = kernel(m, modes, paired=True)
    intervals = []
    for candidate in result["candidates"]:
        if "unresolved" in candidate or "fixed_unresolved" in candidate:
            continue
        try:
            T = np.array(candidate["temperature_K"])
            tail = balance(G, E, T, watts, curvature=True)
            candidate["tail"] = tail
            if "mean_radius_K" in tail:
                radius = tail["mean_radius_K"]
                interval = [float(T.mean()-radius), float(T.mean()+radius)]
                candidate["mean_interval_K"] = interval
                intervals.append(interval)
        except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            candidate["tail"] = dict(unresolved=str(exc))
    if len(intervals) != 2:
        return dict(result, unresolved="need two contracting candidates")
    left, right = sorted(intervals)
    result["mean_gap_K"] = right[0]-left[1]
    if result["mean_gap_K"] <= 0:
        result["unresolved"] = "overlapping mean ranges"
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m", nargs="+", type=int, default=[8, 10])
    parser.add_argument("--modes", nargs="+", type=int, default=[512, 1024, 2048])
    parser.add_argument("--watts", type=float, default=3.995)
    args = parser.parse_args()
    for m in args.m:
        for modes in args.modes:
            print(json.dumps(study(m, modes, args.watts), allow_nan=False), flush=True)
