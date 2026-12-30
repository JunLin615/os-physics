"""Separate active width, centroid and drive parity at two mirrored edges."""
import argparse
import json

import numpy as np

from .base_critical import support
from .base_factor import Elastic, _weights, real
from .base_matrix import taylor


def edges(n, z_m=(.04, .06)):
    boxes = {}
    for name, a, b in (("edge", 80, 100), ("inset", 85, 95), ("half", 90, 110)):
        boxes[name+"_plus"] = (a/1000, b/1000, *z_m)
        boxes[name+"_minus"] = ((100-b)/1000, (100-a)/1000, *z_m)
    return _weights(n, boxes, {"half_minus", "half_plus"})


def split(values):
    """Input pairs in order edge, inset, half, positive side first."""
    edge, inset, half = values.reshape(3, 2)
    rows = {}
    for name, delta in (("width", inset-edge), ("centroid", half-inset),
                        ("combined", half-edge)):
        plus, minus = delta
        rows[name] = dict(plus_rad=float(plus), minus_rad=float(minus),
                          even_rad=float((plus+minus)/2), odd_rad=float((plus-minus)/2))
    return rows


def study(divisions=3, z_m=(.04, .06)):
    if np.finfo(real).nmant <= 52:
        raise RuntimeError("requires extended precision")
    action = Elastic(divisions)
    rows, weights = edges(divisions, z_m)
    _, _, times, drive, tau = support(1)
    samples = [.0065, .0145]
    args = action, action.base, weights, times, drive, 216.83874299135, tau, samples
    coarse = taylor(*args, .0001, 24)
    fine = taylor(*args, .00005, 32)
    if not np.isfinite([coarse, fine]).all():
        raise ArithmeticError("unresolved Taylor propagation")
    values = fine[0]-fine[1]
    change = values-(coarse[0]-coarse[1])
    for row, value in zip(rows.values(), values):
        row["reading_rad"] = float(value)
    return dict(divisions=divisions, samples_s=samples, free_dofs=len(action.base),
                sensors=rows, differences=split(values), step_changes=split(change))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=3)
    parser.add_argument("--z-m", nargs=2, type=float, default=(.04, .06))
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
