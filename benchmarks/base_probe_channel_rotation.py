"""Synthetic projected axes followed by separate 5 and 1 ms filters."""
from copy import deepcopy
import argparse
import json

import numpy as np

from os_physics.project import run
from .base_probe_ends import request as ends


def request(rate_ppm=None, *, memory=False):
    data = ends()
    data["source"] = "Synthetic uniform aperture, 2 mrad before channel filtering"
    data["density_groups"]["pair"]["channel_rotation_knots_rad"] = [-.004, .002, .004]
    data["relative_probes"]["x"]["readout"] = dict(tau_s=.001, initial_m=0.)
    if memory:
        data["relative_probes"]["z"]["readout"]["initial_m"] = 20.e-6
        data["relative_probes"]["x"]["readout"]["initial_m"] = -8.e-6
    for probe in data["relative_probes"].values():
        probe.update(density_cap=1., density_subdivisions=1, delay_knots_s=[0., 25.e-6])
    if rate_ppm is not None:
        data["density_groups"]["pair"]["rate_knots_ppm"] = [-1000., 0., 1000.]
        for probe in data["relative_probes"].values():
            probe["delay_motion_bounds"] = True
    forward = deepcopy(data)
    del forward["density_groups"]
    c, s = np.cos(.002), np.sin(.002)
    for name, axis in [("z", [s, 0., c]), ("x", [c, 0., -s])]:
        probe = forward["relative_probes"][name]
        probe["axis"] = axis
        if rate_ppm is not None:
            del probe["delay_motion_bounds"]
            probe["windows_s"] = (np.asarray(probe["windows_s"])*(1+rate_ppm*1.e-6)).tolist()
        for key in ("density_cap", "density_subdivisions", "delay_knots_s", "free_density",
                    "observed_ends_m"):
            del probe[key]
    for name, row in run(forward, "base_history")["relative_probes"].items():
        trace = np.asarray(row["candidates"][0]["sweep"]["controls_m"])
        data["relative_probes"][name]["observed_ends_m"] = trace[[0, -1], [0, -1]].tolist()
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rate-ppm", type=float)
    parser.add_argument("--memory", action="store_true")
    args = parser.parse_args()
    print(json.dumps(request(args.rate_ppm, memory=args.memory), allow_nan=False))
