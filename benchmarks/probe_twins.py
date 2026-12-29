"""Two locally full-rank fits can agree on every isothermal-start coupon pulse."""
import argparse
from copy import deepcopy
import json

from .probe_joint import reference, study
from os_physics.identify import solve


def experiment():
    data = study()
    light, heavy, cold = data["experiments"]
    second = deepcopy(light)
    second["name"] = "short pulse"
    second["model"].update(times_s=[0., 3., 23.], extra_power_W=[[5., 0.], [0., 0.]])
    for row, value in zip(second["observations"], reference(2., 5., 3., 20., .01, 300.)):
        row["value"] = value
    heavy["holdout"] = True
    data["experiments"] = [light, second, heavy, cold]
    data["initial"] = dict(C=.38, G=.19, lead=.009)
    data["additional_starts"] = [dict(C=.11, G=.055, lead=.011)]
    return data


def compare():
    case = experiment()
    starts = case.pop("additional_starts")
    results = []
    for guess in [case["initial"], *starts]:
        result = solve(**dict(case, initial=guess))
        results.append(dict(rank=result["rank"], estimates=result["estimates"],
                            chi_square=result["chi_square"],
                            holdout_K=[row["error"] for row in result["holdout"]]))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    print(json.dumps(experiment() if parser.parse_args().emit else compare()))
