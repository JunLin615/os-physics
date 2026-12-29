"""Synthetic constant-pressure sliding, unloading and reversal on a thermostat."""
import argparse
import json
if __package__:
    from .transient_contact import decay
else:
    from transient_contact import decay
from os_physics import solve


def stroke(share):
    case = decay(5)
    case["metadata"] = dict(source="synthetic constant pressure, fixed mechanics")
    case["thermal"].update(initial_K=[300.]*8, times_s=[0, 1, 1.25, 2, 3, 4])
    case["steps"] = [dict(support_m=[[0., d*.6e-6, d*.8e-6]]) for d in (2, 10, 10, 7, 0)]
    case["friction_heat_to_faces"] = [share]
    case["tolerance_K"] = 1e-11
    return case


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", type=float)
    args = parser.parse_args()
    if args.emit is not None:
        print(json.dumps(stroke(args.emit)))
    else:
        for f in (0., .25, .5, 1.):
            steps = solve(stroke(f))["history"]
            slide = steps[1]
            print(json.dumps(dict(share=f, temperature_rise_K=slide["temperature_K"][1]-300,
                                  exact_rise_K=f*7e-6/1.025, deposited_W=slide["input_W"],
                                  external_W=slide["friction_external_W"],
                                  worst_J=max(abs(s["imbalance_J"]) for s in steps),
                                  final_J=steps[-1]["resultants"][0]["cumulative_slip_work_J"])))
