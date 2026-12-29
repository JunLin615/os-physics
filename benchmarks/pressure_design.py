"""Test pressure-controlled alternatives when h and E trade against one another."""
import argparse
from copy import deepcopy
import json

from os_physics.identify import solve as fit

if __package__:
    from .pressure_fit import case as calibration
else:
    from pressure_fit import case as calibration


def case(mode="generic"):
    data = calibration()
    free, locked = data["experiments"][:2]
    product = .7 if mode == "generic" else 1.5
    data["initial"] = dict(thermo=-8e-6, expansion=2e-5, pressure=product/56e9, modulus=56e9)
    data["source"] = "synthetic axial loads, 1 nm optical and 4 nm thickness uncertainties"
    bindings = {**free["bindings"], "case/materials/glass/E_Pa": "modulus"}
    for run in (free, locked):
        run["bindings"] = bindings
    locked["observations"][0]["value"] = .004*10*(-8e-6+product*2e-5/3)
    path = "samples/0/path_change_m"
    length = dict(weights={"samples/0/exit_m": 1., "samples/0/entrance_m": -1.})
    runs = [free, locked]
    candidates = []
    for label, ambient in (("air", 1.), ("immersed", 1.25)):
        model = deepcopy(free["model"])
        model["ambient_index"] = ambient
        plate = model["case"]
        plate["thermal"]["fixed_K"] = dict(x=300., hot=300.)
        plate["anchors"]["top"]["traction_Pa"] = [0., 0., -6e6]
        # Uniaxial compression at reference temperature, p = 6 MPa / 3.
        value = .004*6e6/70e9*(product/3-(1.5-ambient))
        runs.append(dict(name="check "+label, model=model, holdout=True, bindings=bindings,
                         observations=[dict(path=path, value=value, sigma=1e-9)]))
        candidates.append(dict(name="propose "+label, model=model, bindings=bindings,
                               readings=[dict(path=path), length]))
    if mode == "thickness":
        runs.append(dict(name="length gauge", model=runs[2]["model"], holdout=False,
                         bindings=bindings, observations=[dict(length, value=-.004*6e6/70e9, sigma=4e-9)]))
    data.update(experiments=runs, forecasts=candidates,
                designs=[dict(name=name, rows=[dict(index=i, sigma=sigma)]) for i, (name, sigma) in
                         enumerate((("air", 1e-9), ("length", 4e-9), ("immersed", 1e-9)))])
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = ["generic", "cancel", "thickness"]
    parser.add_argument("--emit", choices=modes)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit)))
    else:
        for mode in modes:
            r = fit(**case(mode))
            print(json.dumps(dict(mode=mode, rank=r["rank"], estimates=r["estimates"],
                                  designs={k: v["rank"] for k, v in r["designs"].items()},
                                  errors_nm=[1e9*row["error"] for row in r["holdout"]])))
