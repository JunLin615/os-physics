"""Pressure-optic identifiability with free, locked and precompressed windows."""
import argparse
import json

from os_physics.identify import solve as fit

if __package__:
    from .pressure_window import request
else:
    from pressure_window import request


def case(thickness=True):
    bindings = {"dn_per_K": "thermo", "case/materials/glass/alpha_per_K": "expansion",
                "pressure_optic/dn_per_Pa": "pressure"}
    path = "samples/0/path_change_m"
    length = dict(weights={"samples/0/exit_m": 1., "samples/0/entrance_m": -1.})
    runs = []
    for name, change, strain, ambient, held in (
        ("free", 10, None, 1., False), ("locked", 10, 0., 1., False),
        ("cold free", -8, None, 1.25, True), ("cold locked", -8, 0., 1., True),
        ("cold preload", -8, -1e-4, 1., True)):
        model = request(1e-11)["model"]
        model["ambient_index"] = ambient
        model["xy_m"] = [[.0023, .0037]]
        del model["weights"]
        plate = model["case"]
        plate["parts"]["pane"]["shape"] = [1]*3
        plate["thermal"]["fixed_K"] = dict(x=300+change, hot=300+change)
        if strain is not None:
            plate["anchors"]["top"]["displacement_m"] = [None, None, .004*strain]
        axial = 2e-5*change if strain is None else strain
        pressure = 70e9*(2e-5*change-axial)/3
        value = .004*(-8e-6*change+(1.5-ambient)*axial+1e-11*pressure)
        readings = [dict(path=path, value=value, sigma=1e-9)]
        if name == "free" and thickness:
            readings.append(dict(length, value=.004*axial, sigma=4e-9))
        runs.append(dict(name=name, model=model, bindings=bindings, holdout=held, observations=readings))
    # This alternative fits both training paths exactly in the absence of dilatometry.
    initial = dict(thermo=-5e-6, expansion=14e-6, pressure=5e-6/(14e-6*70e9))
    return dict(source="synthetic hydrostatic derivative, exact fixtures, independent 1 nm path and 4 nm length",
                initial=initial, slope_scales=dict(thermo=1e-5, expansion=1e-5, pressure=1e-11),
                experiments=runs, diagnose_null=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["paths", "both"])
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit == "both")))
    else:
        for thickness in (False, True):
            r = fit(**case(thickness))
            print(json.dumps(dict(rank=r["rank"], estimates=r["estimates"], std=r["std"],
                                  errors_nm=[1e9*row["error"] for row in r["holdout"]])))
