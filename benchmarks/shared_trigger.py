"""Check one trigger driving sampling times and exposure edges together."""
import argparse
import json
import numpy as np

from os_physics.modal_design import solve
if __package__:
    from .clock_memory import case
else:
    from clock_memory import case


def triggered(sample_us, edge_us):
    data = case(.5, 50)
    for params in data["parameter_cases"].values():
        params["sample_times_s"] = (np.arange(.5, 250)*.001).tolist()
        params["trigger_s"] = dict(sample=sample_us*1.e-6, open=edge_us*1.e-6, close=edge_us*1.e-6)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", type=float, nargs=2, metavar=("SAMPLE_US", "EDGE_US"))
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(triggered(*args.emit)))
    else:
        for sample, edge in [(0, 0), (100, 0), (100, 100), (100, -100)]:
            r = solve(**triggered(sample, edge))["redundancy"]
            best = r["best"]
            print(json.dumps(dict(sample_us=sample, edge_us=edge, feasible=r["within_joint_limit"],
                                  rms_nm_sqrt_kg=best and best["worst_rms_m_sqrt_kg"]*1.e9)))
