"""Synthetic common in-plane axis registration at both translation endpoints."""
import argparse
import json

import numpy as np

from .base_probe_ends import request as ends


def request(radius_mrad=1.):
    data = ends()
    probes = data["relative_probes"]
    probes["x"]["readout"] = probes["x"]["readout"].copy()
    theta = .002
    c, s = np.cos(theta), np.sin(theta)
    first, second = [np.asarray(probes[p]["observed_ends_m"]) for p in ("z", "x")]
    probes["z"]["observed_ends_m"] = (c*first+s*second).tolist()
    probes["x"]["observed_ends_m"] = (-s*first+c*second).tolist()
    if radius_mrad:
        radius = radius_mrad*.001
        data["density_groups"]["pair"]["rotation_knots_rad"] = [-radius, 0., radius]
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radius-mrad", type=float, default=1.)
    print(json.dumps(request(parser.parse_args().radius_mrad), allow_nan=False))
