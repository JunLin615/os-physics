"""Synthetic distributed back support at a fixed optical and thermal resolution."""
import json

from hex_reference import sweep
from spatial_budget import optics


if __name__ == "__main__":
    heat = optics(8)["heat"]
    for splits in (1, 2, 4):
        supports = [(0., None)]
        for width in (.1, .2, .3):
            supports.extend((width, k) for k in (1.3e17, 1.3e18, 1.3e19, None))
        for row in sweep(heat, 16, 4, 4, supports, root_splits=splits):
            print(json.dumps(row, allow_nan=False), flush=True)
