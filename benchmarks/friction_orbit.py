"""Synthetic continuous sliding on a circle with a prescribed rotating shear."""
import argparse
import json
from math import cos, sin, pi

import numpy as np
from os_physics import solve

if __package__:
    from .friction_heat import stroke
else:
    from friction_heat import stroke


def orbit(count):
    if type(count) is not int or count < 3:
        raise ValueError("use at least three intervals per revolution")
    model = stroke(.5)
    model["metadata"].update(source="synthetic circular slip", intervals=count)
    model["steps"] = []
    model["thermal"]["times_s"] = [0.]
    for j in range(count+1):
        theta = 2*pi*j/count
        y = 3e-6*cos(theta) + 4e-6*sin(theta)
        z = 3e-6*sin(theta) + 4e-6*(1-cos(theta))
        model["steps"].append(dict(support_m=[[0., y, z]]))
        model["thermal"]["times_s"].append(1+j/count)
    return model


def compare(count):
    steps = solve(orbit(count))["history"][1:]
    theta = np.arange(1, count+1)*2*pi/count
    reference = 4e-6*np.column_stack((-np.sin(theta), np.cos(theta)-1))
    anchors = np.array([s["anchor_m"][0][1:] for s in steps])
    errors = np.linalg.norm(anchors-reference, axis=1)
    work = sum(sum(s["slip_work_J"]) for s in steps)
    return dict(intervals=count, work_J=work, error_J=work-24e-6*pi,
                peak_anchor_error_m=float(errors.max()), final_anchor_error_m=float(errors[-1]),
                deposited_J=sum(s["input_J"] for s in steps),
                elastic_J=steps[-1]["resultants"][0]["shear_elastic_J"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int)
    args = parser.parse_args()
    if args.emit is not None:
        print(json.dumps(orbit(args.emit)))
    else:
        for n in (4, 8, 16, 32, 64, 128):
            print(json.dumps(compare(n)))
