"""Vary only the two vertical cell counts at fixed in-plane resolution."""
import json
from pathlib import Path

from os_physics import solve


if __name__ == "__main__":
    case = json.loads((Path(__file__).parents[1]/"examples/bow_switch.json").read_text())
    case["degree"] = 3
    spec = case["switch"]
    del spec["thermal_degree"], spec["lateral_degree"]
    spec.update(duration_us=.5, ends_us=[.25])
    for nz in (1, 2, 3):
        for mz in (1, 2, 3):
            spec["grid"] = dict(cells=[1, 1, nz], order=3, heat_cells=[1, 1, mz], heat_order=2)
            print(json.dumps(solve(case)["switch"], allow_nan=False), flush=True)
