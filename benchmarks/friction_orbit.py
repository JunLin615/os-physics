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


def orbit(count, rule="endpoint"):
    if type(count) is not int or count < 3:
        raise ValueError("use at least three intervals per revolution")
    model = stroke(.5)
    model["slip_rule"] = rule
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


def straight(spring, motion, radius):
    """Exact constant-pressure segment in displacement units for the orbit."""
    length = np.linalg.norm(motion)
    if not length:
        return spring.copy(), 0.
    direction = motion/length
    along = spring @ direction
    # Positive exit root from the elastic disk, including inward reversals.
    exit_distance = -along + np.sqrt(max(0., along**2 + radius**2 - spring @ spring))
    if length <= exit_distance:
        return spring + motion, 0.
    unit = (spring + exit_distance*direction)/radius
    a = unit @ direction
    x = (length-exit_distance)/radius
    # Scale cosh and sinh by exp(-x) to avoid overflow.
    c, s = .5*(1+np.exp(-2*x)), -.5*np.expm1(-2*x)
    ratio = c+a*s
    final = ((a*c+s)*direction + np.exp(-x)*(unit-a*direction))/ratio
    distance = radius*(x+np.log(ratio))
    return radius*final, distance


def polygon(model):
    points = np.array([step["support_m"][0][1:] for step in model["steps"]])
    spring = points[0]
    work = 0.
    for motion in np.diff(points, axis=0):
        spring, travel = straight(spring, motion, 3e-6)
        work += 3*travel
    return work, spring-points[-1]


def compare(count, rule="endpoint"):
    model = orbit(count, rule)
    chord_work, chord_anchor = polygon(model)
    steps = solve(model)["history"][1:]
    theta = np.arange(1, count+1)*2*pi/count
    reference = 4e-6*np.column_stack((-np.sin(theta), np.cos(theta)-1))
    anchors = np.array([s["anchor_m"][0][1:] for s in steps])
    errors = np.linalg.norm(anchors-reference, axis=1)
    work = sum(sum(s["slip_work_J"]) for s in steps)
    return dict(intervals=count, work_J=work, error_J=work-24e-6*pi,
                polygon_error_J=float(chord_work-24e-6*pi), update_error_J=float(work-chord_work),
                polygon_drift_m=float(np.linalg.norm(chord_anchor)),
                update_drift_m=float(np.linalg.norm(anchors[-1]-chord_anchor)),
                peak_anchor_error_m=float(errors.max()), final_anchor_error_m=float(errors[-1]),
                deposited_J=sum(s["input_J"] for s in steps),
                elastic_J=steps[-1]["resultants"][0]["shear_elastic_J"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int)
    parser.add_argument("--rule", choices=["endpoint", "chord"], default="endpoint")
    args = parser.parse_args()
    if args.emit is not None:
        print(json.dumps(orbit(args.emit, args.rule)))
    else:
        for n in (4, 8, 16, 32, 64, 128):
            print(json.dumps(compare(n, args.rule)))
