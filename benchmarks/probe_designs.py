"""Which additional probe reading reduces uncertainty in the cooling forecast?"""
import argparse
from copy import deepcopy
import json
from math import sqrt

from .probe_joint import study
from os_physics.identify import solve


def plan():
    data = study()
    light, heavy, check = data["experiments"]
    data.update(forecasts=[], designs=[])
    for name, run, seconds, bath in [
            ("repeat", light, 4., 300.), ("long coast", light, 20., 300.),
            ("heavy coast", heavy, 20., 300.), ("warm bath", light, 4., 310.),
            ("target", check, 8., 295.)]:
        model = deepcopy(run["model"])
        model["times_s"][-1] = model["times_s"][1]+seconds
        model["convection"][0][2] = bath
        if name != "target":
            data["designs"].append(dict(name=name, rows=[
                dict(index=len(data["forecasts"]), sigma=.02)]))
        data["forecasts"].append(dict(name=name, model=model, bindings=run["bindings"].copy(),
                                      readings=[dict(path="history_K/2/1")]))
    return data


def compare():
    result = solve(**plan())
    return {name: sqrt(row["forecast_covariance"][-1][-1])
            for name, row in result["designs"].items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    print(json.dumps(plan() if parser.parse_args().emit else compare()))
