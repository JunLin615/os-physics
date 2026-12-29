"""Synthetic pulse. Resolve the thermal signal against a coupling control."""
import argparse
import json

import numpy as np
from os_physics import solve

if __package__:
    from .pad_exposure import pulse
else:
    from pad_exposure import pulse


def case(pad, n, count, share, tolerance_K):
    model = pulse(pad, n, count)
    model.update(friction_heat_to_faces=[share], tolerance_K=tolerance_K, tolerance_N=1e-10)
    return model


def compare(pad, n, count, tolerance_K=1e-10):
    cold = case(pad, n, count, 0., tolerance_K)
    reference = solve(cold)["history"]
    rows = []
    for share in (.5, 1.):
        model = case(pad, n, count, share, tolerance_K)
        steps = solve(model)["history"]
        delta = np.array([step["temperature_K"] for step in steps])-np.array(
            [step["temperature_K"] for step in reference])
        j, node = np.unravel_index(np.abs(delta).argmax(), delta.shape)
        work = np.array([sum(step["slip_work_J"]) for step in steps])
        dt = np.diff(model["thermal"]["times_s"])
        deposited = np.array([sum(step["friction_nodal_W"]) for step in steps])
        external = np.array([step["friction_external_W"] for step in steps])
        rows.append(dict(share=share, work_J=float(work.sum()), preload_J=float(work[0]),
                         hot_J=float(work[1:1+count].sum()), peak_generated_W=float(max(work/dt)),
                         peak_delta_K=float(delta[j, node]), node_m=model["structure"]["nodes_m"][node],
                         time_s=steps[j]["time_s"], partition_error_J=float(max(abs(work-dt*(deposited+external)))),
                         worst_balance_J=max(abs(step["imbalance_J"]) for step in steps)))
    return dict(**cold["metadata"], tolerance_K=tolerance_K, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=float)
    parser.add_argument("--pad", choices=["inner", "outer"], default="outer")
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--count", type=int, default=8)
    parser.add_argument("--tolerance", type=float, default=1e-10)
    args = parser.parse_args()
    parameters = args.pad, args.n, args.count
    result = (case(*parameters, args.emit, args.tolerance) if args.emit is not None
              else compare(*parameters, args.tolerance))
    print(json.dumps(result, allow_nan=False))
