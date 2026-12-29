"""Split nested P2 refinement from Q1 temperature resampling at frozen cooling."""
import argparse
import json

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from os_physics.mesh import solve as mesh

from .fixture_diagonals import volume_mean
from .fixture_feedback import study as feedback, _reflected_path
from .fixture_local import stress_path
from .fixture_transfer import GAP, SIZE, _mechanical, basis


def prolong(counts, field, target):
    """Evaluate the same Q1 field on a nested grid, x index fastest."""
    if any(t % n for n, t in zip(counts, target)):
        raise ValueError("expected nested refinement")
    axes = [np.linspace(0., h, n+1) for h, n in zip(SIZE, counts)]
    values = np.asarray(field).reshape(np.array(counts)+1, order="F")
    return RegularGridInterpolator(axes, values)(mesh(target, SIZE, "bench")["nodes_m"])


def study(plane=2, layers=2, thermal_layers=4, plane_factor=1, layer_factor=2,
          reverse_z=False, path_m=(.018, .00271, .00041, .020, .00295, .00059),
          *, recouple=False):
    sizes = plane, layers, thermal_layers, plane_factor, layer_factor
    if any(type(n) is not int or n < 1 for n in sizes) or type(reverse_z) is not bool:
        raise ValueError("expected positive integer counts and boolean orientation")
    source = feedback("P1", plane, thermal_layers, plane, layers, trilinear=True,
                      path_m=path_m, include_temperature=True)
    result = dict(source=source, reverse_z=reverse_z, rows=[])
    if "unresolved" in source:
        return result
    temp = np.array(source.pop("thermal_delta_K"))
    coarse = source["mechanical"]
    fine = (coarse[0]*plane_factor, coarse[1]*plane_factor, layers*layer_factor)

    def sample(grid):
        return basis(mesh(grid, SIZE, "bench")["nodes_m"], source["thermal"], "P1") @ temp

    base = sample(coarse)
    held = prolong(coarse, base, fine)
    direct = sample(fine)
    result["max_resampling_K"] = float(np.max(abs(held-direct)))
    for label, counts, field in (("coarse", coarse, base), ("held", fine, held),
                                 ("resampled", fine, direct)):
        row = dict(case=label, mechanical=counts,
                   mean_delta_K=volume_mean(counts, field, True, reverse_z))
        result["rows"].append(row)
        if label == "coarse" and not reverse_z:
            row.update(tilt_nrad=source["history"][-1]["tilt_nrad"], path=source["path"])
            continue
        settings = dict(plane=counts[0]//10, layers=counts[2], gap_nm=GAP)
        motion = dict(trilinear=True)
        try:
            row["tilt_nrad"] = _mechanical("P1", field, settings, source["depth"],
                                           trace=motion, reverse_z=reverse_z, trilinear=True)
            row["path"] = (_reflected_path(path_m, counts, field, motion) if reverse_z
                           else stress_path(path_m, "P1", counts, field, motion))
        except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
    if recouple:
        row = dict(case="recoupled", mechanical=fine)
        result["rows"].append(row)
        try:
            run = feedback("P1", plane, thermal_layers, fine[0]//10, fine[2],
                           reverse_z=reverse_z, trilinear=True, include_temperature=True,
                           initial_delta_K=temp, path_m=path_m)
            result["restart"] = run
            if "unresolved" in run:
                row["unresolved"] = run["unresolved"]
                return result
            updated = np.asarray(run.pop("thermal_delta_K"))
            field = basis(mesh(fine, SIZE, "bench")["nodes_m"], source["thermal"], "P1") @ updated
            row.update(tilt_nrad=run["history"][-1]["tilt_nrad"], path=run["path"],
                       max_feedback_K=float(np.max(abs(updated-temp))),
                       mean_delta_K=volume_mean(fine, field, True, reverse_z))
        except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
        if all("path" in r for r in result["rows"]):
            changes = {}
            for previous, current in zip(result["rows"], result["rows"][1:]):
                delta = {key: current["path"][key]-previous["path"][key]
                         for key in ("mean_normal_Pa", "std_normal_Pa", "rms_shear_Pa")}
                delta["tilt_nrad"] = current["tilt_nrad"]-previous["tilt_nrad"]
                changes[current["case"]] = delta
            result["changes_from_previous"] = changes
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("plane", "layers", "thermal-layers", "plane-factor", "layer-factor"):
        parser.add_argument("--"+key, type=int, default=argparse.SUPPRESS)
    parser.add_argument("--recouple", action="store_true")
    parser.add_argument("--reverse-z", action="store_true")
    parser.add_argument("--path-m", type=float, nargs=6, default=argparse.SUPPRESS)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
