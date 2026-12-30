"""Finite-duration shutter averages of filtered Q2 readings under clock errors."""
import argparse
import json

import numpy as np

from .base_critical import support
from .base_factor import Elastic, _weights, real
from .base_hex import _trace, assemble
from .base_matrix import taylor
from .base_rates import bound


def average(knots, integral, width_s):
    """Translate both ends of a fixed-duration physical gate with its center."""
    if not 0 < width_s < knots[-1]-knots[0]:
        raise ValueError("need a positive shutter width shorter than the history")
    half = width_s/2
    a, b = knots[0]+half, knots[-1]-half
    steps = np.unique(np.r_[knots-half, knots+half])
    if half < 8*np.spacing(knots[-1]):
        raise ValueError("shutter too short for floating point endpoints")

    def trace(t):
        t = np.asarray(t, float)
        if not np.all((a <= t) & (t <= b)):
            raise ValueError("shutter extends beyond history")
        return (integral(t+half)-integral(t-half))/width_s

    return steps[(steps >= a) & (steps <= b)], trace


def study(divisions=2, transverse=None, widths_s=(.00025, .00025)):
    widths = np.asarray(widths_s, float)
    if widths.shape != (2,) or not np.all((widths > 0) & (widths < .010)):
        raise ValueError("need two positive physical durations under 10 ms")
    boxes = dict(first=(.08, .1, .075, .095), second=(-.01, .01, .075, .095))
    sensors, weights = _weights(divisions, boxes, {"second"}, transverse=transverse)
    _, _, times, drive, tau = support(1)
    damping = 216.83874299135
    traces = []
    for i, box in enumerate(boxes.values()):
        m, k, load, w, _ = assemble(divisions, transverse=transverse, bounds_m=box,
                                    allow_partial=i == 1)
        knots, integral = _trace(m, k, load, w, times, drive, damping, tau, integrate=True)
        traces.append(average(knots, integral, widths[i]))
    (a, first), (b, second) = traces
    # Only the center windows must be disjoint. Each translated integral
    # covers its full gate, even when it straddles a drive slope change.
    knots = np.r_[a[a < .0105], .0105, b[b > .0105]]
    result = bound(knots, first, second=second)
    keys = ("minimum", "maximum")
    pairs = np.array([[.0065, .0145]] + [result[k][p+"samples_s"]
                     for k in keys for p in ("", "independent_")])
    ends = np.stack((pairs-widths/2, pairs+widths/2))
    action = Elastic(divisions, transverse=transverse)
    areas = taylor(action, action.base, weights, times, drive, damping, tau,
                   ends.ravel(), .00005, 32, integrate=True).reshape(2, len(pairs), 2, 2)
    if np.finfo(real).nmant <= 52 or not np.isfinite(areas).all():
        raise ArithmeticError("need finite extended precision propagation")
    readings = np.diagonal(areas[1]-areas[0], axis1=1, axis2=2)/widths
    difference = readings[:, 0]-readings[:, 1]
    for i, key in enumerate(keys):
        result[key]["taylor_rad"] = float(difference[2*i+1])
        result[key]["independent_taylor_rad"] = float(difference[2*i+2])
    ny, nz = (divisions, divisions) if transverse is None else transverse
    return dict(cells=[2*divisions, ny, nz], sensors=sensors, widths_s=widths.tolist(),
                nominal_rad=float(difference[0]), **result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=2)
    parser.add_argument("--transverse", type=int, nargs=2)
    parser.add_argument("--widths-s", type=float, nargs=2, default=[.00025, .00025])
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
