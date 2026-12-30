"""Counterfactual changes in downstream spatial averaging on two scored near traces."""

import argparse
import json
from pathlib import Path

import numpy as np

from os_physics import solve
from .fin_causal import L, M, RHO, C, records
from .fin_logger import ideal_timer


def inputs(run, pairs, width):
    t, a, _ = run
    alpha = 15/(RHO*C)
    return dict(kind="fin_pair", times_s=t.tolist(), clock_Hz=5,
                near_K=(300+(a-a[0])).tolist(), ambient_K=300,
                length_m=float(L-.007), position_m=.0078,
                diffusivity_m2_s=float(alpha), loss_per_s=float(alpha*M*M),
                near_width_m=.002, far_width_m=width, compare_point=True, tip_pairs=1, width_pairs=pairs)


def compare(run, pairs):
    point = solve(inputs(run, pairs, .002))
    results = []
    for width in [.001,.003,.004]:
        row = solve(inputs(run, pairs, width))
        delta = np.array(row["rise_K"])-point["rise_K"]
        allowance = np.array(row["radius_K"])+point["radius_K"]
        i = int(np.argmax(abs(delta)))
        comparison = row["point_comparison"]
        matched = np.array(comparison["matched_change_K"])
        j = int(np.argmax(abs(matched)))
        results.append(dict(matched_K=float(matched[j]), matched_at_s=float(run[0][j]),
                            matched_radius_K=max(comparison["matched_radius_K"]),
                            delay_bound_s=comparison["mean_delay_bound_s"], width_m=width, at_s=float(run[0][i]), delta_K=float(delta[i]),
                            maximum_tail_K=float(max(allowance)),
                            steady_ratio=row["steady_gain"]/point["steady_gain"]))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("--pairs", type=int, default=64)
    parser.add_argument("--emit", type=float)
    args = parser.parse_args()
    runs = ideal_timer(records(args.first,args.second))
    if args.emit is not None:
        print(json.dumps(inputs(runs[0],args.pairs,args.emit), allow_nan=False))
    else:
        print(json.dumps([compare(run,args.pairs) for run in runs], allow_nan=False))
