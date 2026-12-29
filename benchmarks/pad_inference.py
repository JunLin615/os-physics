"""Calibrate a bilateral pad from synthetic signed loads with a cooling holdout."""
import argparse
import json

from .stop_fit import case as unilateral


def case(single=False):
    study = unilateral()
    study["source"] = "Synthetic signed bilateral pad, independent 1 N errors and 0.01 N m moment error"
    study["initial"] = dict(rest=0., stiffness=4e12)
    for i, run in enumerate(study["experiments"]):
        stop = run["model"]["structure"]["stops"][0]
        del stop["gap_m"]
        stop["rest_m"] = 0.
        del run["bindings"]["structure/stops/0/gap_m"]
        run["bindings"]["structure/stops/0/rest_m"] = "rest"
        rise = (6,10,8,-6)[i]
        if i == 3:
            run["name"] = "cooling"
            run["model"]["fixed_K"] = {k:300.+rise for k in run["model"]["fixed_K"]}
        force = (-.4e-6-.24e-6*rise)/(1/5e8+.36/3.5e8)
        run["observations"][0]["value"] = .013*force if i == 2 else force
    if single:
        study["experiments"][1]["holdout"] = True
    return study


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--single", action="store_true")
    print(json.dumps(case(parser.parse_args().single)))
