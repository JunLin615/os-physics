"""Two independent side corrections before the first mixed corner influence."""
import argparse
import json
from math import hypot, sqrt

import numpy as np

from .base_probe_arrival_plane import END, _solve, compare, normal


CORNER = hypot(.2, .027, .044)/sqrt(1920.)
GATES = np.array([[4640, 4670], [4680, 4690], [4690, 4710]])


def study(cells=10, order=4, step_us=5, check=False):
    xy, number = _solve(cells, order, step_us, False, GATES, CORNER)
    xz, _ = _solve(cells, order, step_us, False, GATES, CORNER, z_plane=True)
    plane = normal(GATES)
    active = np.where(GATES[:, 1:] * 1e-6 < END, 0., xz)
    combined = np.column_stack((plane+xy[:, 0]+active[:, 0], xy[:, 1], active[:, 1]))
    report = dict(cells=[2*cells, cells], degree=order, step_us=step_us, stability_number=number,
                  first_z_s=END, corner_s=CORNER, gates_us=GATES.tolist(),
                  normal_mean_m=plane.tolist(), xy_side_m=xy.tolist(), xz_side_m=xz.tolist(),
                  absolute_induced_m=combined.tolist())
    if check:
        report["tetra12_minus_planes_xy_m"] = compare(combined[:, :2], GATES)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=10)
    parser.add_argument("--order", type=int, default=4)
    parser.add_argument("--step-us", type=int, default=5)
    parser.add_argument("--check", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
