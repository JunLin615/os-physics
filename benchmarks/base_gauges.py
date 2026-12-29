"""Equal strain on two faces of a base-driven synthetic tetrahedron."""
import argparse
import json
from pathlib import Path

import numpy as np


def request(steps=32):
    if type(steps) is not int or steps < 1:
        raise ValueError("positive time step count required")
    path = Path(__file__).resolve().parents[1]/"studies/base_pulse.json"
    data = json.loads(path.read_text())
    data.update(times_s=np.linspace(0., .1, steps+1).tolist(), base_m_s2=[[0,0,1.]]*(steps+1),
                mass_per_s=0., stiffness_s=0., gauges={},
                pairs=dict(axial=dict(reference="xz", sensor="yz")))
    for name, face, times in (("xz", [0,1,3], [.01,.03,.05]),
                              ("yz", [0,2,3], [.02,.04,.06])):
        points = [data["structure"]["nodes_m"][i] for i in face]
        data["gauges"][name] = dict(triangles=[face], axis=[0,0,1], pose=True,
            patch=dict(nodes_m=points, triangles=[[0,2,1]]), window_s=[0.,.1],
            sample_times_s=times, readout=dict(tau_s=.005))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=32)
    print(json.dumps(request(parser.parse_args().steps), allow_nan=False))
