"""Compare thermal and superposed mechanical contributions to mirror readings."""
import json
from pathlib import Path
import sys


def loaded():
    from benchmarks.offset_mirror import dilatation
    case = dilatation()
    case["anchors"]["heater"]["traction_Pa"] = dict(
        origin_m=[.02, .005, .005], value_Pa=[0, 100, -200],
        gradient_Pa_m=[[0, 2e5, -1e5], [0, 0, 0], [0, 0, 0]])
    return case


def compare(count=4):
    import numpy as np
    from scipy.interpolate import RegularGridInterpolator
    from benchmarks.offset_hex import mechanics
    from benchmarks.pulse_hex import pulse
    from os_physics import solve

    case = loaded()
    traction = case["anchors"]["heater"].pop("traction_Pa")
    tet = []
    for active in (False, True):
        if active:
            case["anchors"]["heater"]["traction_Pa"] = traction
        m = solve(case)["anchors"]["heater"]["mirror"]
        tet.append(np.array([*(np.array(m["path_gradient"][1:])*1e6), m["residual_rms_m"]*1e9]))
    t = case["thermal"]
    ref = pulse(t, count, count)
    interp = RegularGridInterpolator(ref["axes_m"], np.array(ref["temperature_K"][-1]))
    hexa = mechanics(lambda x: interp(x.T)-t["reference_K"], 2, 2, 8, .1,
                     case["materials"], traction)

    def readings(pair):
        return dict(thermal=pair[0].tolist(), loaded=pair[1].tolist(),
                    change=(pair[1]-pair[0]).tolist())

    return dict(columns=["y_ppm", "z_ppm", "rms_nm"], heat_cells=count,
                tetrahedra=readings(tet), hexahedra=readings(hexa))


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    print(json.dumps(loaded() if "--emit" in sys.argv else compare(), allow_nan=False))
