"""Translated two-axis response with four equal-area calibration cells."""
import argparse
import json

from .base_probe_vector import request as vector


def request(relative_percent=10, *, asymmetric=False):
    if type(relative_percent) is not int or not 0 <= relative_percent <= 100:
        raise ValueError("choose a percentage from zero to 100")
    data = vector(1.)
    knots = [0., .5, 1.]
    bounds = [(100-relative_percent)/400, (100+relative_percent)/400]
    data["density_groups"]["pair"]["response_cells"] = dict(
        u=knots, v=knots, mass_bounds=[[bounds, bounds], [bounds, bounds]])
    if asymmetric:
        data["density_groups"]["pair"]["response_cells"] = dict(
            u=knots, v=[0., 1.], mass_bounds=[[["7/10", "7/10"]], [["3/10", "3/10"]]])
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--percent", type=int, default=10)
    parser.add_argument("--asymmetric", action="store_true")
    args = parser.parse_args()
    print(json.dumps(request(args.percent, asymmetric=args.asymmetric), allow_nan=False))
