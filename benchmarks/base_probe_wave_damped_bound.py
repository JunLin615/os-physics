"""Causal side-strip estimate using the state at the end of a balanced ramp."""
import argparse
import json
from math import sqrt

import numpy as np

from .base_probe_wave_drag import ACCEL, DRAG, POINT, SIZE, SPEED, TAU, TIMES
from .base_probe_wave_side import GATES_US, bound, split_bound


def ramp_cover(count=1024, r=1/3, s=3.):
    """Bound 2(1-sinc(x))*sqrt((1+r²x²)(s²+x²)/s)/x², x≥0."""
    if type(count) is not int or count <= 0 or not 0 < r < np.inf or not 0 < s < np.inf:
        raise ValueError("positive count and energy scales required")

    def weight(x):
        return np.sqrt((1+(r*x)**2)*(s*s+x*x)/s)

    # At zero use 1-cos(z) <= z²/2 under the sinc integral.
    low, high = .25, 32.
    near = weight(low)/3
    edges = np.geomspace(low, high, count+1)
    a, b = edges[:-1], edges[1:]
    # |sinc'| <= 1/2 by integrating t*sin(tx) over the unit interval.
    # weight(x)/x² decreases on the positive half-line.
    middle = 2*(1-np.sinc((a+b)/(2*np.pi))+(b-a)/4)*weight(a)/a**2
    tail = 2*(1+1/high)*weight(high)/high**2
    return float(max(near, max(middle), tail))


def study(radius_mm=1., reference_mm=4., count=1024):
    radius, reference = radius_mm*.001, reference_mm*.001
    gates = GATES_US*1.e-6
    first, limit, old = bound(radius, reference, gates)
    previous = split_bound(radius, reference)
    age = np.maximum(gates-first, 0.)
    if age.max() > first:
        raise ValueError("extension must finish before observation")
    length = POINT[0]
    direction = ACCEL[[0, 2], 1]
    jerk = np.linalg.norm(direction)/TIMES[1]
    speed = np.linalg.norm(direction*SPEED[:2])/np.linalg.norm(direction)
    trace_speed = sqrt((3-1/3)*SPEED[1]**2)
    weight = sqrt(.5/radius+.5/reference)
    r = 1/3
    multiplier = ramp_cover(count, r)
    factor = weight*sqrt(length*SIZE[2]/(trace_speed*r))*jerk/TAU[0]

    def integrated(power):
        return (np.diff(age**(power+3))/np.diff(gates)).ravel()/(
            (power+1)*(power+2)*(power+3))

    elastic = factor*sqrt(speed/length)*multiplier*integrated(2)
    damping = factor*DRAG*(1+4*r)*integrated(2.5)
    return dict(gates_us=GATES_US.tolist(), earliest_s=first, limit_s=limit, grid=count,
                multiplier=multiplier, old_m=old.tolist(), split_m=previous.tolist(),
                elastic_m=elastic.tolist(), damping_allowance_m=damping.tolist(),
                continued_m=(elastic+damping).tolist(),
                combined_m=np.minimum(previous, elastic+damping).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=1024)
    parser.add_argument("--radius-mm", type=float, default=1.)
    parser.add_argument("--reference-mm", type=float, default=4.)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
