"""Use a fixed synthetic beam report with a separate event clock."""
import json
from pathlib import Path
import sys

import numpy as np

from os_physics.photonics import beam_events


if __name__ == "__main__":
    model = json.loads((Path(__file__).parents[1]/"examples/assembly.json").read_text())
    options = {}
    if sys.argv[2:] == ["--bounded"]:
        options = dict(support_s=[[0., .5], [.5, 1.]], max_rate_per_s=[4., 4.])
    elif sys.argv[2:]:
        raise ValueError("optional --bounded only")
    print(json.dumps(beam_events(
        model, json.load(sys.stdin), source=sys.argv[1], offsets_s=[.25, .75],
        equivalent_s=[.001, .001], duration_s=1., initial_rise_K=[0.]*4,
        capacity_J_K=(.002*np.eye(4)).tolist(),
        conductance_W_K=(.004*np.eye(4)).tolist(), **options), allow_nan=False))
