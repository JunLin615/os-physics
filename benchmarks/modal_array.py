"""End-face observability of a three-mode cluster with finite receptor footprints."""
import argparse
import json

import numpy as np
from os_physics.correlate import correlate
from os_physics.support_drive import quadratic_nodes
if __package__:
    from .public_modes import model
else:
    from public_modes import model


def study():
    case = dict(model(1), modes=9)
    points = quadratic_nodes(case["nodes_m"], case["tetrahedra"])
    channels, centers = {}, {}
    for name, y, direction in (("y", .25, 1), ("z", .25, 2), ("right", .5, 2), ("left", 0., 2)):
        taps = []
        for z, weight in zip([.25, .5, .75], [.25, .5, .25]):
            xyz = [20., y, z]
            idx = np.flatnonzero((points == xyz).all(axis=1)).item()
            taps.append(dict(node=idx, weight=weight, point_m=xyz))
        channels[name] = dict(direction=np.eye(3)[direction].tolist(), taps=taps)
        # Independent rigid end fields: y, z translation and 4 rad/m scaled twist.
        centers[name] = [float(direction == 1), float(direction == 2), 4*(y-.25)]
    observations = {name: dict(frequency_Hz=69., uncertainty_Hz=1.,
                               shape={key: row[i] for key, row in centers.items()})
                    for i, name in enumerate(("bend_y", "bend_z", "twist"))}
    common = dict(predicted=[5, 6, 7], observed=list(observations), rank_rtol=1e-8)
    return dict(model=case, frame="beam", source="Synthetic rigid end fields, no measurements",
                channels=channels, observations=observations, min_mac=.5, cluster_Hz=.5,
                model_error_Hz=1., tolerance_m=1.e-9,
                subspaces=dict(center=dict(common, holdout=["left", "right"]),
                               edge=dict(common, holdout=["left"]), all=common))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    data = study()
    print(json.dumps(data if args.emit else correlate(**data)["subspaces"], allow_nan=False))
