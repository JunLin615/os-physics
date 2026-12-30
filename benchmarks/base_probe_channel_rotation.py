"""Synthetic projected axes followed by separate 5 and 1 ms filters."""
from copy import deepcopy
import json

import numpy as np

from os_physics.project import run
from .base_probe_ends import request as ends


def request():
    data = ends()
    data["source"] = "Synthetic uniform aperture, 2 mrad before channel filtering"
    data["density_groups"]["pair"]["channel_rotation_knots_rad"] = [-.004, .002, .004]
    data["relative_probes"]["x"]["readout"] = dict(tau_s=.001, initial_m=0.)
    for probe in data["relative_probes"].values():
        probe.update(density_cap=1., density_subdivisions=1, delay_knots_s=[0., 25.e-6])
    forward = deepcopy(data)
    del forward["density_groups"]
    c, s = np.cos(.002), np.sin(.002)
    for name, axis in [("z", [s, 0., c]), ("x", [c, 0., -s])]:
        probe = forward["relative_probes"][name]
        probe["axis"] = axis
        for key in ("density_cap", "density_subdivisions", "delay_knots_s", "free_density",
                    "observed_ends_m"):
            del probe[key]
    for name, row in run(forward, "base_history")["relative_probes"].items():
        trace = np.asarray(row["candidates"][0]["sweep"]["controls_m"])
        data["relative_probes"][name]["observed_ends_m"] = trace[[0, -1], [0, -1]].tolist()
    return data


if __name__ == "__main__":
    print(json.dumps(request(), allow_nan=False))
