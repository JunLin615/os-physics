"""Separate pressure-integration and solid time-step effects on moving rail heat."""
import argparse
import json

import numpy as np

from os_physics import solve
from .rail_temperature import case


def model(n=1, rule="affine"):
    if type(n) is not int or n < 1:
        raise ValueError("expected positive steps per stroke")
    data = case(32)
    data["slip_rule"] = "linear"
    data["rail"]["heat_rule"] = rule
    data["patches"][0].update(bath_K=298., background_W_m2K=100.)
    points = np.array([[0., 0., 0.], [0., 3.e-6, 0.], [2.e-6, .010003, 0.], [0., .002003, 0.]])
    data["steps"] = [dict(support_m=[p.tolist()]) for a, b in zip(points, points[1:])
                     for p in np.linspace(a, b, n+1)[1:]]
    data["thermal"]["times_s"] = np.linspace(0., 3., 3*n+1).tolist()
    return data


def compare(n, rule):
    data = model(n, rule)
    try:
        history = solve(data)["history"]
    except RuntimeError as exc:
        return dict(n=n, rule=rule, unresolved=str(exc))
    return dict(n=n, rule=rule, exchanged_J=sum(sum(r["heat_out_W"]) for r in history)/n,
                min_final_K=min(history[-1]["temperature_K"]),
                max_imbalance_J=max(abs(r["imbalance_J"]) for r in history),
                rail_stored_J=history[-1]["rail"]["stored_J"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", nargs="+", type=int, default=[1, 2, 4, 8, 16])
    for n in parser.parse_args().steps:
        for rule in ("endpoint", "affine"):
            print(json.dumps(compare(n, rule), allow_nan=False), flush=True)
