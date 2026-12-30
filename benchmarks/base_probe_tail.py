"""Check discarded-mode envelopes at a fixed tip probe under synthetic CSV ramps."""
import json

import numpy as np

from os_physics.project import run
from .base_critical import support
from .base_probes import request


def study():
    case = request()
    case.update(structure=support(1)[0], mass_per_s=20., stiffness_s=.0001)
    probe = case["relative_probes"]["side"]
    del probe["log"]
    probe.update(point_m=[.2, .08, .06], truncation_bound=True,
                 readout=dict(tau_s=.005, initial_m=0.))
    for count in (24, 2, 8, 16):
        result = run(dict(case, count=count), "base_history")
        point, = result["relative_probes"]["side"]["candidates"]
        if count == 24:
            full = point
        differences = {key: np.subtract(point[key], full[key]).tolist()
                       for key in ("predicted_m", "unfiltered_m")}
        yield dict(count=count, relative_to_full=differences, **point)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
