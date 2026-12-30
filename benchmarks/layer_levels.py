"""Compare the same equivalent stress levels across mechanical meshes."""
import json

from os_physics import solve
from .layer_spatial import model_for


def case(a, b, heated=True):
    model, _ = model_for(a, b, heated)
    del model["peak_band_Pa"], model["stress_points"]
    model.update(peak_bisections=6, stress_thresholds={
        str(t): dict(criterion="von_mises_max", at_least_Pa=t*1e6)
        for t in ((14, 16) if heated else (3.5,))})
    return model


if __name__ == "__main__":
    for a, b in ((2, 1), (4, 1), (2, 2), (4, 2), (6, 2)):
        for depth in (0, 6):
            levels = solve(dict(case(a, b), peak_bisections=depth))["mechanics"]["stress_extrema"]
            print(json.dumps(dict(shape=[a, b, b], depth=depth, levels=levels["thresholds"]),
                             allow_nan=False), flush=True)
