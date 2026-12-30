"""Bound the used eighth aperture on ideal P1 meshes against one fixed target."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np

from os_physics.mesh import solve as mesh
from .base_probe_gap import upward
from .base_probe_wave_audit import fit, overlay, rational
from .base_probe_wave_defect import study as defect
from .base_probe_wave_drag import EDGES, SIZE, green


def ideal_grid(n, k, mirror):
    grid = mesh([n, k, k], list(SIZE), "bench", mirror_axes=mirror)
    for i in grid["node_sets"]["x+"]:
        j = i//(n+1)
        grid["nodes_m"][i][1:] = [Q(24*(j % (k+1)), 100*k), Q(18*(j//(k+1)), 100*k)]
    return grid


def study(meshes, cells=32, divisions=8, cap=12, radius_mm=10, *, green_bound=False):
    if not meshes or any(type(x) is not int or x < 1 for x in (cells, divisions, cap, radius_mm)):
        raise ValueError("provide meshes and positive counts, cap and radius")
    areas, points, maps = overlay([ideal_grid(*row) for row in meshes])
    step = Q(1, 50000*cells)
    shifts = [j*step for j in range(cells+1)]
    times = [[Q(t)+shift for t in EDGES] for shift in shifts]
    rounded = np.array([[upward(x) for x in group] for group in times])
    edges, index = np.unique(rounded.ravel(), return_inverse=True)
    index = index.reshape(rounded.shape)
    drift = max(Q(y)-x for a, b in zip(times, rounded, strict=True)
                for x, y in zip(a, b, strict=True))
    narrow = min(b-a for a, b in zip(times[0][:-1], times[0][1:], strict=True))
    if green_bound:
        from .base_probe_green_box import study as reference
        check = reference()
        target = np.asarray(check["reference_m"])
    else:
        target = green(48)
    readings = rational(target).ravel()
    fields, margin, tail = [], Q(0), Q(0)
    for (n, k, mirror), weights in zip(meshes, maps, strict=True):
        trial = {}
        defect(n, k, mirror, edges=edges, trace=trial)
        speed = trial["speed_m_s"]
        margin = max(margin, speed*step**2/(4*narrow)*10**9)
        tail = max(tail, (trial["error_m"]+speed*drift)*10**9)
        prefix = np.pad(np.cumsum(trial["areas"], axis=0), ((1, 0), (0, 0)))
        integrals = np.diff(prefix[index], axis=1)
        widths = np.diff(rational(rounded), axis=1)
        means = (integrals/widths[:, :, None]).reshape(len(shifts), -1, len(weights.T), 3)
        nodes = means.transpose(0, 2, 1, 3).reshape(len(shifts), len(weights.T), -1)
        fields.append(weights @ ((nodes-readings)*10**9))
    if green_bound:
        tail += Q(check["difference_nm"])
    tiles = np.column_stack((np.arange(cells), np.arange(cells)+1))
    result = fit(meshes, cells, divisions, cap, radius_mm, 0., areas, points,
                 shifts, np.zeros(len(shifts)), tiles, fields, [margin]*cells, tail)
    result.update(fixed_reference_m=target.tolist(), shift_step_s=str(step))
    if green_bound:
        result["green_error_nm"] = check["difference_nm"]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=32)
    parser.add_argument("--divisions", type=int, default=8)
    parser.add_argument("--green-bound", action="store_true")
    parser.add_argument("--pair", action="store_true")
    args = parser.parse_args()
    jobs = [(28, 2, ""), (40, 2, "x")] if args.pair else [(26, 2, "")]
    print(json.dumps(study(jobs, args.cells, args.divisions, green_bound=args.green_bound), allow_nan=False))
