"""Can a side strain gauge and a load meter identify the window modulus?"""
import argparse
import json

from os_physics.identify import solve as fit

if __package__:
    from .pressure_design import case as calibration
else:
    from pressure_design import case as calibration


def case(mode="both"):
    data = calibration("cancel")
    data["source"] = "synthetic window, 1 nm paths, 4 nm dilation, 60 kPa meter, 1 microstrain gauges"
    data["initial"]["load"] = 4.8e6 if mode == "gauge" else 6e6
    pressure = "case/anchors/top/pressure_Pa"
    for run in data["experiments"][2:]:
        pane = run["model"]["case"]
        del pane["anchors"]["top"]["traction_Pa"]
        pane["anchors"]["top"]["pressure_Pa"] = 6e6
        pane["strain_gauges"] = {name: dict(anchor="y", axis=axis) for name, axis in
                                 (("axial", [0, 0, 1]), ("lateral", [1, 0, 0]), ("diagonal", [1, 0, 1]))}
        run["bindings"] = {**run["bindings"], pressure: "load"}
    readings = []
    if mode != "gauge":
        readings.append(dict(path="input/"+pressure, value=6e6, sigma=6e4))
    if mode != "meter":
        readings.append(dict(path="strain_gauges/axial/strain", value=-6e6/70e9, sigma=1e-6))
    air = data["experiments"][2]
    data["experiments"].append(dict(air, name="controls", holdout=False, observations=readings))
    data["forecasts"] = [dict(name="layout", model=air["model"], bindings=air["bindings"],
                              readings=[dict(path=f"strain_gauges/{key}/strain")
                                        for key in ("axial", "lateral", "diagonal")])]
    data["designs"] = [dict(name=name, rows=[dict(index=i, sigma=1e-6)]) for i, name in
                       enumerate(("axial", "lateral", "diagonal"))]
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = ["gauge", "meter", "both"]
    parser.add_argument("--emit", choices=modes)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit)))
    else:
        for mode in modes:
            r = fit(**case(mode))
            print(json.dumps(dict(mode=mode, rank=r["rank"], estimates=r["estimates"], std=r["std"],
                                  designs={k: v["rank"] for k, v in r["designs"].items()})))
