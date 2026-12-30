"""Freeze the coarse Ritz model and change axial and section degrees independently."""
import argparse
import json

import numpy as np

from os_physics.base_response import _check_count
from .base_probe_cross_drive import contributions
from .base_probe_cross_space import contrast


def study(p=3, enriched=4, count=25, angle_deg=90., modulus_Pa=480.):
    if type(enriched) is not int or type(p) is not int or not 1 <= p < enriched:
        raise ValueError("require increasing positive degrees")
    square, low = contributions(p, angle_deg, modulus_Pa)
    _check_count(count, square)
    tail = -low[count:].sum(axis=0)
    base = low.sum(axis=0)
    shifts = {}
    cases = {}
    for key, x, yz in (("axial", 2*enriched, p), ("section", 2*p, enriched),
                       ("both", 2*enriched, enriched)):
        _, terms = contributions(yz, angle_deg, modulus_Pa, axial=x)
        shifts[key] = base-terms.sum(axis=0)
        cases[key] = dict(degrees=[x, yz, yz], full_change_m=shifts[key].tolist(),
                          **contrast(tail, shifts[key]))
    # Use one drive and one window even when individual maxima occur elsewhere.
    joint = cases["both"]
    direction = np.array(joint["drive_coefficients"])
    w = joint["window_index"]
    shifts["interaction"] = shifts["both"]-shifts["axial"]-shifts["section"]
    components = {name: (value[w] @ direction).tolist() for name, value in shifts.items()}
    return dict(p=p, enriched=enriched, count=count, angle_deg=angle_deg, modulus_Pa=modulus_Pa,
                base_m=base.tolist(), tail_m=tail.tolist(), cases=cases,
                joint_components_m=components, interaction_m=shifts["interaction"].tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p", type=int, default=3)
    parser.add_argument("--enriched", type=int, default=4)
    parser.add_argument("--count", type=int, default=25)
    parser.add_argument("--angle-deg", type=float, default=90.)
    parser.add_argument("--modulus-Pa", type=float, default=480.)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
