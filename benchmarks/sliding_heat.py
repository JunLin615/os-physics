"""Synthetic actuator bias versus time averaging on a sliding pad."""
import argparse
import json
from pathlib import Path

import numpy as np

from os_physics import solve


def case(n, bias_m):
    data = json.loads((Path(__file__).resolve().parents[1]/"examples/sliding.json").read_text())
    data["network"] = dict(power_W=[0]*6, capacity_J_K=[.01]*6, initial_K=[300]*6,
                           links=[[0, 1, .02], [2, 3, .01], [3, 4, .01], [4, 5, .01]],
                           integrator="exponential")
    t = np.r_[np.linspace(0, 1, n+1), np.linspace(1, 3, n+1)[1:]]
    for key in ("a_m", "b_m"):
        points = np.array(data[key])
        if key == "a_m":
            points[1] += bias_m
        data[key] = np.stack([np.interp(t, data["times_s"], x) for x in points.T], axis=1).tolist()
    data["times_s"] = t.tolist()
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    if parser.parse_args().emit:
        print(json.dumps(case(32, 10e-6)))
    else:
        print("steps/stroke  bias_um  heat_mJ  outer_B_at_turn_mK  stored_minus_heat_J")
        for n in (1, 8, 32, 128):
            for bias in (0, 10):
                r = solve(case(n, bias*1e-6))
                heat = sum(row["dissipated_J"] for row in r["history"])
                temperature = r["thermal"]["history_K"]
                stored = .01*sum(x-300 for x in temperature[-1])
                print(n, bias, heat*1e3, (temperature[n][-1]-300)*1e3, stored-heat)
