"""Separate material and thickness changes at fixed guide sensors and clock."""
import json
from pathlib import Path

from .bow_grid_ramp import study


if __name__ == "__main__":
    case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
    case["patches_m"] = [.00025, .0002, .0002]
    for changed, material in (({}, {}), (dict(thickness_m=.0009), {}),
                              (dict(E_Pa=77e9), {}), ({}, dict(density_kg_m3=2970.)),
                              ({}, dict(capacity_J_m3_K=2.64e6))):
        row = study(dict(case, **changed), 2, 2, 3, 1, .5, ends_us=(.25,), **material)
        print(json.dumps(dict(row, overrides=changed | material), allow_nan=False), flush=True)
