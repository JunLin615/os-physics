"""Check the record grid needed for a synthetic three-mode cluster."""
import argparse
import json
import numpy as np

from os_physics.modal_design import solve
if __package__:
    from .layout_loss import search
else:
    from layout_loss import search


def trial(step_ms, cutoff=None, skew_ms=None):
    study = search()
    study["redundancy"].update(count=5, max_joint_gain=.5)
    study["omitted_ratio"] = .1
    times = (np.arange(0, 241+step_ms, step_ms)*.001).tolist()
    study["parameter_cases"]["unchanged"] = dict(frequency_scale=1., damping_ratio=.01)
    for case in study["parameter_cases"].values():
        case["sample_times_s"] = times
        if cutoff is not None:
            case["lowpass_Hz"] = cutoff
        if skew_ms is not None:
            case["sample_skew_s"] = dict(right=skew_ms*.001)
    return study


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", type=int, choices=(1, 2, 4, 8, 16))
    parser.add_argument("--lowpass", type=float, help="first-order analog cutoff in Hz")
    parser.add_argument("--right-ms", type=float, help="right channel actual time minus timestamp in ms")
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(trial(args.emit, args.lowpass, args.right_ms)))
    else:
        for step in (16, 8, 4, 2, 1):
            result = solve(**trial(step, args.lowpass, args.right_ms))
            row = result["layouts"]["tip"]["parameter_bias"]["unchanged"]
            print(json.dumps(dict(step_ms=step, initial_bias_gain=row["initial_bias_gain"],
                                  feasible=result["redundancy"]["within_joint_limit"])))
