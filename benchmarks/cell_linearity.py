"""Synthetic hot and cold holdouts with quadratic load response and common thermometry."""
import argparse
from copy import deepcopy
import json

from os_physics import solve

if __package__:
    from .coupon_tare import case as base
    from .aluminum_motion import properties
else:
    from coupon_tare import case as base
    from aluminum_motion import properties


def case(correct=True, split=True):
    req = base(split)
    req["source"] = "Synthetic aluminum loads, common cell thermometry and quadratic indication"
    runs = req["experiments"]
    cold = deepcopy(runs[-1])
    cold["name"] = "81K"
    cold["model"]["restraint"]["final_K"] = [81.]
    cold["model"]["restraint"]["tare"]["sensor_K"] = [82.]
    runs.append(cold)
    q = 3e-6
    for run in runs:
        data = run["model"]["restraint"]
        data.update(linearity=dict(range_N=3000., quadratic_per_N=q if correct else 0.))
        data["tare"]["drift_N_K"] = .4
        data["sources"]["calibration"]["sensor_K"] = [.3]
        data["sources"]["probe"] = dict(sensor_K=[.5])
        sensor = data["tare"]["sensor_K"][0]
        e, length = properties(data["final_K"][0])
        force = -1e-4*e*(length/properties(95.)[1]-1.)
        offset = -3.+.4*(sensor-95.)
        budget = solve(run["model"])["restraint"]
        for i, row in enumerate(run["observations"]):
            factors = budget["unloaded_shared_N" if i else "indicated_shared_N"]
            row.update(value=offset if i else force + q*force**2 + offset,
                       shared={k:v[0] for k,v in factors.items()})
    return req


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeat", action="store_true")
    parser.add_argument("--linear", action="store_true")
    args = parser.parse_args()
    print(json.dumps(case(not args.linear, not args.repeat)))
