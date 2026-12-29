"""Reverse the coolant route without changing friction, heaters or sampling."""
import argparse
import json
from pathlib import Path

import numpy as np

from os_physics import solve


def case(n, reverse=False):
    data = json.loads((Path(__file__).parents[1]/"examples/sliding_passive.json").read_text())
    t = np.arange(2*n+1)/n
    data.update(source="synthetic sliding mount with two cooled pads",
                times_s=t.tolist(), a_m=(.001*(t[:, None]+[1,3])).tolist(),
                closure_m=data["closure_m"][:1]*len(t), b_m=data["b_m"][:1]*len(t))
    data["thermal_closure_m_K"] = [row+[0,0] for row in data["thermal_closure_m_K"]]
    network = data["network"]
    network["power_W"].extend([0,0])
    network["capacity_J_K"].extend([.002,.002])
    network["initial_K"].extend([300,300])
    network.update(path_energy=True, links=[[0,5,.006],[1,6,.006]],
                   coolant_streams=[dict(source="synthetic mixed chambers",
                                         nodes=[6,5] if reverse else [5,6],
                                         inlet_K=300, capacity_rate_W_K=.005)])
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["forward","reverse"])
    parser.add_argument("--steps", type=int, default=4)
    args = parser.parse_args()
    if args.steps <= 0:
        parser.error("positive steps per second required")
    if args.emit:
        print(json.dumps(case(args.steps, args.emit=="reverse")))
    else:
        print("steps/s route release_s engagement_s coolant_J dissipated_J")
        for n in [2,4,8,16]:
            for reverse in (False,True):
                fb = solve(case(n, reverse))["thermal_feedback"]
                if fb["status"] != "converged":
                    raise ArithmeticError("unresolved feedback")
                result = fb["replay"]
                events = result["contact_events"]
                times = [next((e["time_s"] for e in events if e["point"]==i), None)
                         for i in (0,1)]
                heat = sum(sum(r["coolant_J"][0]) for r in result["thermal"]["intervals"])
                print(n, "reverse" if reverse else "forward", *times, heat,
                      result["energy"]["total"]["dissipation_J"])
