"""Causal pulse trains with matching sampled records and differing exposures."""
import argparse
import json
import math

from os_physics import solve
from .fin_hidden import case


def train(index, heights):
    model = case(index)
    model["times_s"] = [j/20 for j in range(4*len(heights)+1)]
    values = [300.] * len(model["times_s"])
    values[index::4] = [300.+x for x in heights]
    model["boundary_K"] = values
    return model


def matched(windows):
    """Use samples of the other pulse's step train as successive amplitudes."""
    if type(windows) is not int or windows < 1:
        raise ValueError("need a positive count of matched windows")
    models = []
    for i in (1, 3):
        other = solve(train(4-i, [1.]*windows))["thermometer"]
        # A unit-bounded positive input has indication rise in [0,1].
        # Scale by ramp duration to enforce a boundary speed of at most 1 K/s.
        heights = [.05*(v-300.) for v in other["indicated_K"][4::4]]
        # Append one extra observation after both trains have stopped.
        models.append(train(i, heights+[0.]))
    return models


def study(windows=8):
    models = matched(windows)
    a, b = (solve(m)["thermometer"] for m in models)
    diffs = [x-y for x, y in zip(a["indicated_K"][4::4], b["indicated_K"][4::4])]
    means = [x-y for x, y in zip(a["interval_mean_K"], b["interval_mean_K"])]
    return dict(windows=windows, nominal_sample_difference_K=diffs[:-1],
                after_stop_K=diffs[-1],
                nominal_exposure_difference_K=[math.fsum(means[j:j+4])/4
                                               for j in range(0, 4*windows, 4)],
                max_speed_K_s=[20*max(abs(x-y) for x, y in zip(v, v[1:]))
                               for v in (m["boundary_K"] for m in models)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--windows", type=int, default=8)
    parser.add_argument("--emit", choices=["early", "late"])
    args = parser.parse_args()
    result = (matched(args.windows)[int(args.emit == "late")] if args.emit
              else study(args.windows))
    print(json.dumps(result, allow_nan=False))
