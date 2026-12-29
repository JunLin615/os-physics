"""One kilohertz synthetic bending, with analytic centroid and rotation."""
import json
from pathlib import Path
import numpy as np

from os_physics.patch_motion import solve


def study(steps):
    data = json.loads((Path(__file__).resolve().parents[1]/"studies/patch_motion.json").read_text())
    t = np.linspace(0., .002, 2*steps+1)
    field = np.cos(2*np.pi*1000*t)[:, None, None]*np.array(data["displacement_m"][1])
    data.update(times_s=t, window_s=[0., .002], displacement_m=field, frequencies_Hz=[1000.])
    result = solve(**data)
    relative = result["relative"]
    return dict(samples_per_cycle=steps, mean_nm=relative["mean_m"][2]*1e9,
                std_nm=relative["temporal_std_m"][2]*1e9,
                std_error_nm=relative["temporal_std_m"][2]*1e9-np.sqrt(2),
                sampling=result["sampling"][0])


if __name__ == "__main__":
    for steps in [1, 2, 4, 8, 16, 32]:
        print(json.dumps(study(steps), allow_nan=False))
