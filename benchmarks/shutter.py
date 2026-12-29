"""Convert one cantilever support response into a two-probe exposure case."""
import json

import numpy as np

from os_physics import solve
if __package__:
    from .sparse_sweep import cantilever
else:
    from sparse_sweep import cantilever


def drive(n=1, frequency_Hz=1000):
    setup = cantilever((8*n, 2*n, 2*n))
    structure = setup["structure"]
    x = np.asarray(structure["nodes_m"])
    observe = [int(np.flatnonzero(np.all(np.isclose(x, [u,.015,.02]), axis=1))[0])
               for u in (.03, .12)]
    base = [1e-6 if i % 3 == 2 else 0. for i in structure["fixed"]]
    return dict(kind="support_drive", structure=structure, observe=observe,
                drive_Hz=[frequency_Hz], stiffness_s=setup["stiffness_s"],
                prescribed_real_m=[base], prescribed_imag_m=[[0.]*len(base)])


def exposure(n=1, frequency_Hz=1000):
    response = solve(drive(n, frequency_Hz))
    sample = response["samples"][0]

    def channel(index):
        return dict(tones=[[sample["frequency_Hz"], sample["displacement_real_m"][index][2],
                            sample["displacement_imag_m"][index][2]]])

    return dict(kind="shutter", frame=response["frame"], source=f"synthetic cantilever n={n}",
                baseline_m=.09, near=channel(0), far=channel(1),
                windows_s=[[0,.00025,0,.00025], [0,.00025,.00025,.0005], [0,.001,0,.001]])


if __name__ == "__main__":
    print(json.dumps(exposure()))
