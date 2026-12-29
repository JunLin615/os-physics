"""Check the record grid needed for a synthetic three-mode cluster."""
import argparse
import json
import numpy as np

from os_physics.modal_design import solve
if __package__:
    from .layout_loss import search
else:
    from layout_loss import search


def trial(step_ms):
    study = search()
    study["redundancy"].update(count=5, max_joint_gain=.5)
    study["omitted_ratio"] = .1
    times = (np.arange(0, 241+step_ms, step_ms)*.001).tolist()
    study["parameter_cases"]["unchanged"] = dict(frequency_scale=1., damping_ratio=.01)
    for case in study["parameter_cases"].values():
        case["sample_times_s"] = times
    return study


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", type=int, choices=(1, 2, 4, 8, 16))
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(trial(args.emit)))
    else:
        for step in (16, 8, 4, 2, 1):
            result = solve(**trial(step))
            row = result["layouts"]["tip"]["parameter_bias"]["unchanged"]
            print(json.dumps(dict(step_ms=step, initial_bias_gain=row["initial_bias_gain"],
                                  feasible=result["redundancy"]["within_joint_limit"])))
