"""Joint heater and coolant uncertainty with finite observation windows."""
import argparse
import json

from cooled_pads import case
from os_physics.ensemble import solve


def study(n, reverse):
    flow = "network/coolant_streams/0/capacity_rate_W_K"
    heater = "network/power_W/1"
    return dict(source="synthetic joint weights, no calibrated frequencies",
                model=case(n, reverse), parameters={flow:"W/K", heater:"W"},
                readings={"thermal_feedback/replay/energy/total/dissipation_J":"J"},
                samples=[dict(probability=p, values={flow:g, heater:w})
                         for p,g,w in [(.25,.008,.003), (.5,.005,.006), (.25,.003,.008)]],
                contact_events=[dict(point=0,transition="release",occurrence=1),
                                dict(point=1,transition="engage",occurrence=1)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["forward","reverse"])
    parser.add_argument("--steps", type=int, default=4)
    args = parser.parse_args()
    if args.steps < 1:
        parser.error("positive step count required")
    if args.emit:
        print(json.dumps(study(args.steps,args.emit=="reverse")))
    else:
        for direction in (False,True):
            data = solve(**study(args.steps,direction))
            print("reverse" if direction else "forward", data["contact_events"], data["mean"][-1])
