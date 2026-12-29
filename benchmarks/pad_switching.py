"""Repeated synthetic heater switching on passive sliding pads."""
import argparse
import json
from pathlib import Path

import numpy as np

from os_physics import solve


def case(n):
    data = json.loads((Path(__file__).parents[1]/"examples/sliding_passive.json").read_text())
    t = np.arange(8*n+1)/n
    # Two strokes in each direction. Both heaters are off on the return.
    x = 2-abs(t%4-2)
    network = data["network"]
    network.update(power_W=[0]*5,
                   extra_power_W=[network["power_W"] if s%4 < 2 else [0]*5 for s in t[:-1]],
                   convection=[[0,.01,300],[1,.007,300]])
    data.update(feedback_iterations=80, times_s=t.tolist(), a_m=(.001*(x[:,None]+[1,3])).tolist(),
                closure_m=data["closure_m"][:1]*len(t), b_m=data["b_m"][:1]*len(t))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int)
    parser.add_argument("--study", action="store_true", help="wrap the case for sliding_refinement")
    args = parser.parse_args()
    if args.emit is not None:
        if args.emit <= 0:
            parser.error("positive steps per second required")
        data = case(args.emit)
        print(json.dumps(dict(case=data) if args.study else data))
    else:
        for n in (1, 2, 4, 8, 16):
            fb = solve(case(n))["thermal_feedback"]
            if fb["status"] != "converged":
                raise ArithmeticError("unresolved feedback")
            replay = fb["replay"]
            total = replay["energy"]["total"]
            if abs(total["external_heat_J"]-.064) > 1e-14 or abs(total["imbalance_J"]) > 1e-10:
                raise ArithmeticError("heater or coupled energy mismatch")
            print(n, total["dissipation_J"], [(e["point"], e["transition"], round(e["time_s"],6))
                                               for e in replay["contact_events"]])
