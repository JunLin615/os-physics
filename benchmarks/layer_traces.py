"""Rebind physical stress locations at and around a bonded interface."""
import argparse
import json
from math import nextafter

from os_physics import solve
from .layer_crossing import crossing_case


def case(n=3):
    model, _ = crossing_case(n, True)
    for key in ("stress_points", "stress_extrema", "peak_band_Pa"):
        del model[key]
    model["stress_traces"] = {
        name: dict(frame="plate", point_m=[x, y, y]) for name, x, y in (
            ("left", nextafter(.01, 0.), .005), ("center", .01, .005),
            ("right", nextafter(.01, 1.), .005), ("corner", .01, 0.))}
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    model = case()
    print(json.dumps(model if args.emit else solve(model)["mechanics"]["stress_traces"],
                     allow_nan=False))
