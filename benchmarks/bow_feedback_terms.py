"""Which temperature components drive aperture tilt on independent in-plane grids?"""
import argparse
import json
from pathlib import Path

from os_physics import solve


def request(n, m):
    case = json.loads((Path(__file__).parents[1]/"examples/bow_switch.json").read_text())
    case["metadata"]["source"] = "Synthetic supported square with a linear stiffness ramp"
    case["degree"] = 3
    spec = case["switch"]
    del spec["thermal_degree"], spec["lateral_degree"]
    spec.update(duration_us=.5, ends_us=[.25], patch_temperature=True, split_feedback=True,
                grid=dict(cells=[n, n, 2], order=3, heat_cells=[m, m, 3], heat_order=2))
    return case


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, nargs=2, metavar=("N", "M"))
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(request(*args.emit)))
    else:
        for n in (1, 2):
            for m in (1, 2):
                result = solve(request(n, m))["switch"]
                print(json.dumps(result, allow_nan=False), flush=True)
