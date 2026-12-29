"""Compare sensor layouts before deciding which amplitudes to record."""
from copy import deepcopy
import argparse
import json

import numpy as np
from os_physics.modal_design import solve
from os_physics.support_drive import quadratic_nodes
if __package__:
    from .modal_array import study
else:
    from modal_array import study


def design():
    setup = study()
    model = setup["model"]
    channels = setup["channels"]
    points = quadratic_nodes(model["nodes_m"], model["tetrahedra"])
    for key in list(channels):
        new = deepcopy(channels[key])
        for tap in new["taps"]:
            tap["point_m"][0] = 10.
            tap["node"] = np.flatnonzero((points == tap["point_m"]).all(axis=1)).item()
        channels["mid_"+key] = new
    offsets = np.array([0, 1, 1, 1]*2)
    covariance = 1.e-18*(np.eye(8)+4*np.outer(offsets, offsets))
    layouts = dict(center=["y", "z"], tip=["y", "z", "left", "right"],
                   split=["y", "right", "mid_left", "mid_z"], all=list(channels))
    return dict(source="Synthetic 1 nm independent and 2 nm shared z displacement noise",
                frame=model["frame"], model=model, channels=channels, layouts=layouts,
                target=[5, 6, 7], cluster_Hz=.5, rank_rtol=1.e-8, tolerance_m=1.e-9,
                noise_m2=dict(channels=list(channels), covariance=covariance.tolist()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    case = design()
    print(json.dumps(case if args.emit else solve(**case), allow_nan=False))
