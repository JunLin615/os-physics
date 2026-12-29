"""Reconstruct unmeasured displacements from synthetic free decay on a fixed tetrahedron."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from os_physics.modal_design import solve


def study():
    case = json.loads((Path(__file__).resolve().parents[1]/"studies/shear.json").read_text())
    channels = case["channels"]
    for sign, name in [(1, "sum"), (-1, "difference")]:
        channels[name] = dict(channels["x"], direction=(np.array([1., sign, 0])/np.sqrt(2)).tolist())
    channels.pop("z")
    windows = [[i*.01, i*.01+.004] for i in range(8)]
    # Free motion at the apex. M=20 kg and K=80000 N/m per shear coordinate.
    damping = .02
    A = np.array([[0, 1], [-4000, -2*damping*np.sqrt(4000)]])
    motion = np.array([[1.e-6, -2.e-6], [.1e-3, .2e-3]])
    displacement = np.array([np.linalg.solve(A, expm(A*b)-expm(A*a))[0] @ motion/(b-a)
                             for a, b in windows])
    x, y = displacement.T
    readings = dict(x=(x+1.e-9).tolist(), y=(y-2.e-9).tolist(), sum=((x+y)/np.sqrt(2)).tolist())
    return dict(source="Synthetic matrix exponential with +1 and -2 nm constant training offsets",
                model=case["model"], frame="bench", layouts=dict(pair=["x", "y"]), channels=channels,
                target=[0, 1], tolerance_m=1.e-12, cluster_Hz=.01, rank_rtol=1.e-10,
                noise_m2=dict(channels=list(channels), covariance=(np.eye(4)*1.e-18).tolist()),
                ringdown=dict(windows_s=windows, damping_ratio=damping), readings_m=readings)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    data = study()
    print(json.dumps(data if args.emit else solve(**data)["layouts"]["pair"]["fit"]))
