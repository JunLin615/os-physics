"""Which gauge distinguishes lateral contraction from the axial strain calibration?"""
import argparse
import json

from os_physics.identify import solve as fit

if __package__:
    from .window_gauge import case as axial
else:
    from window_gauge import case as axial


def case(mode="lateral", nu=.25):
    data = axial()
    data["initial"].update(modulus=70e9, pressure=1.5/70e9, ratio=0.)
    for run in data["experiments"]+data["forecasts"]:
        run["bindings"]["case/materials/glass/nu"] = "ratio"
    if mode != "axial":
        strain = (nu if mode == "lateral" else .5*(nu-1))*6e6/70e9
        data["experiments"][-1]["observations"].append(
            dict(path=f"strain_gauges/{mode}/strain", value=strain, sigma=1e-6))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = ["axial", "diagonal", "lateral"]
    parser.add_argument("--emit", choices=modes)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit)))
    else:
        for mode in modes:
            result = fit(**case(mode))
            print(json.dumps(dict(mode=mode, rank=result["rank"], nu=result["estimates"][-1],
                                  std=result["std"] and result["std"][-1])))
