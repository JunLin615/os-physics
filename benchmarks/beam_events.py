"""Use a fixed synthetic beam report with a separate event clock."""
import json
from pathlib import Path
import sys

import numpy as np

from os_physics.photonics import beam_events


if __name__ == "__main__":
    model = json.loads((Path(__file__).parents[1]/"examples/assembly.json").read_text())
    print(json.dumps(beam_events(
        model, json.load(sys.stdin), source=sys.argv[1], offsets_s=[.25, .75],
        equivalent_s=[.001, .001], duration_s=1., initial_rise_K=[0.]*4,
        capacity_J_K=(.002*np.eye(4)).tolist(),
        conductance_W_K=(.004*np.eye(4)).tolist()), allow_nan=False))
