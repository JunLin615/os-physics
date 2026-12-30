"""Probe pressure feedback from two temperature starts on either diagonal."""
import argparse
import json

import numpy as np

from os_physics.mesh import solve as mesh

from .fixture_cross import PATH
from .fixture_feedback import study as feedback
from .fixture_transfer import SIZE


def pair(plane, layers, reverse_z, *, thermal_plane=2, thermal_layers=4,
         max_steps=16, tolerance_K=1e-9, heater_W=0., probes=None,
         mechanical_cooling=False, adjoint=False, project_shoe=False, trace_plane=None):
    """Hold the thermal discretization, load and bath fixed across restarts."""
    sizes = (plane, layers, thermal_plane, thermal_layers, max_steps)
    if any(type(v) is not int or v < 1 for v in sizes):
        raise ValueError("expected positive integer mesh sizes and iteration limit")
    if type(reverse_z) is not bool or not 0 < tolerance_K < np.inf:
        raise ValueError("expected boolean reverse_z and positive finite tolerance")
    shape = (10*thermal_plane, 2*thermal_plane, thermal_layers)
    z = np.array(mesh(shape, SIZE, "bench")["nodes_m"])[:, 2]
    result = dict(mechanical=(10*plane, 2*plane, layers), thermal=shape, reverse_z=reverse_z,
                  tolerance_K=tolerance_K, max_steps=max_steps)
    for label, seed in (("uniform", np.full_like(z, .1)), ("gradient", .1-.2*(1-z/SIZE[2]))):
        try:
            run = feedback("P1", thermal_plane, thermal_layers, plane, layers,
                           reverse_z=reverse_z, trilinear=True, path_m=PATH,
                           initial_delta_K=seed, include_temperature=True,
                           heater_W=heater_W, probes=probes, mechanical_cooling=mechanical_cooling,
                           adjoint=adjoint, project_shoe=project_shoe, trace_plane=trace_plane,
                           max_steps=max_steps, tolerance_K=tolerance_K)
        except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            run = dict(unresolved=str(exc))
        result[label] = run
    a, b = result["uniform"], result["gradient"]
    if any("unresolved" in r for r in (a, b)):
        result["unresolved"] = "incomplete pair"
        return result
    diff = np.array(b["thermal_delta_K"])-a["thermal_delta_K"]
    change = {k: b["history"][-1][k]-a["history"][-1][k]
              for k in ("tilt_nrad", "total_W", "extra_W")}
    change["max_abs_delta_K"] = float(np.max(abs(diff)))
    if any("unresolved" in r["path"] for r in (a, b)):
        change["unresolved"] = "incomplete path"
    else:
        for key in ("mean_normal_Pa", "rms_shear_Pa"):
            change[key] = b["path"][key]-a["path"][key]
    result["gradient_minus_uniform"] = change
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reverse-z", action="store_true")
    parser.add_argument("--tolerance-K", type=float, default=1e-9)
    parser.add_argument("--max-steps", type=int, default=16)
    args = parser.parse_args()
    for p, n in ((1, 2), (2, 2), (1, 4), (2, 4)):
        print(json.dumps(pair(p, n, **vars(args)), allow_nan=False), flush=True)
