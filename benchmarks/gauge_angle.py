"""How does a common mounting error masquerade as a changed Poisson ratio?"""
import argparse
import json
from math import cos, pi, sin

from os_physics.identify import solve as fit

if __package__:
    from .poisson_gauges import case as calibration
else:
    from poisson_gauges import case as calibration


def case(mode="rosette", angle=.15):
    data = calibration()
    data["initial"]["ratio"] = .25
    data["source"] += ", common in-plane rotation, analytical uniaxial strain"
    controls = data["experiments"][-1]
    if mode != "fixed":
        data["initial"]["rotation"] = 0.
        for run in data["experiments"][2:]+data["forecasts"]:
            for name, gauge in run["model"]["case"]["strain_gauges"].items():
                gauge["offset_rad"] = 0.
                run["bindings"][f"case/strain_gauges/{name}/offset_rad"] = "rotation"
    readings = controls["observations"]
    if mode == "rosette":
        readings.append(dict(path="strain_gauges/diagonal/strain", sigma=1e-6))
    for row, theta in zip(readings[1:], [0., pi/2, pi/4]):
        actual = theta-angle
        row["value"] = 6e6/70e9*(.25*sin(actual)**2-cos(actual)**2)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = ["fixed", "pair", "rosette"]
    parser.add_argument("--emit", choices=modes)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit)))
    else:
        for mode in modes:
            r = fit(**case(mode))
            print(json.dumps(dict(mode=mode, rank=r["rank"], estimates=r["estimates"], std=r["std"],
                                  diagonal_rank=r["designs"]["diagonal"]["rank"],
                                  holdout_nm=[1e9*row["error"] for row in r["holdout"]])))
