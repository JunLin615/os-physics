"""Bound changes between grids under the same physical trigger schedule."""
import argparse
import json

import numpy as np

from .base_continuous import interval
from .base_critical import support
from .base_factor import Elastic, _weights, real
from .base_hex import _trace, assemble
from .base_matrix import taylor
from .base_rates import bound


def matched(knots, first, second, slabs=32, guard_rad=1e-14):
    """Optimize two channel differences over a common clock polygon."""
    if type(slabs) is not int or slabs <= 0:
        raise ValueError("need positive integer slab count")
    result = bound(knots, first, second=second, guard_rad=guard_rad)
    vertices = np.array(result["vertices_s"])
    left, right = vertices.min(axis=0), vertices.max(axis=0)
    skew = vertices[:, 1]-vertices[:, 0]
    edges = np.linspace(left[0], right[0], slabs+1)
    if not np.all(np.diff(edges) > 0):
        raise ValueError("slabs too narrow")
    # Every feasible pair lies in at least one rectangle. Its second
    # coordinate must obey both the clock span and the skew limits.
    lower, upper = [], []

    def extrema(trace, a, b):
        # Pad for rounding when converting endpoints to center and radius.
        radius = (b-a)/2+8*np.spacing(max(abs(a), abs(b)))
        row = interval(knots, trace, [(a+b)/2], [1.], radius, 10, guard_rad)
        return row["minimum"]["range_rad"][0], row["maximum"]["range_rad"][1]

    for a, b in zip(edges, edges[1:]):
        c, d = max(left[1], a+skew.min()), min(right[1], b+skew.max())
        lo, hi = extrema(first, a, b)
        small, large = extrema(second, c, d)
        lower.append(np.nextafter(lo-large, -np.inf))
        upper.append(np.nextafter(hi-small, np.inf))
    bottom = result["minimum"]["range_rad"]
    top = result["maximum"]["range_rad"]
    bottom[0], top[1] = max(bottom[0], min(lower)), min(top[1], max(upper))
    if bottom[0] > bottom[1] or top[0] > top[1]:
        raise ArithmeticError("inconsistent edge and slab bounds")
    result["slabs"] = slabs
    return result


def histories(counts):
    nx, ny, nz = counts
    boxes = dict(first=(.08, .1, .075, .095), second=(-.01, .01, .075, .095))
    _, _, times, drive, tau = support(1)
    damping = 216.83874299135
    sensors, weights = _weights(nx, boxes, {"second"}, transverse=(ny, nz))
    knots, channels = [], []
    for i, box in enumerate(boxes.values()):
        m, k, load, w, _ = assemble(nx, transverse=(ny, nz), bounds_m=box,
                                    allow_partial=i == 1)
        steps, trace = _trace(m, k, load, w, times, drive, damping, tau)
        knots.append(steps[steps > .0105] if i else steps[steps < .0105])
        channels.append(trace)

    def check(samples):
        action = Elastic(nx, transverse=(ny, nz))
        out = taylor(action, action.base, weights, times, drive, damping, tau,
                     np.ravel(samples), .00005, 32)
        if np.finfo(real).nmant <= 52 or not np.isfinite(out).all():
            raise ArithmeticError("need finite extended precision propagation")
        return out[::2, 0]-out[1::2, 1]

    return np.r_[knots[0], .0105, knots[1]], channels, check, sensors


def study(base=(2, 2, 2), target=(3, 2, 2), slabs=32):
    a, coarse, check_a, sensors = histories(base)
    b, fine, check_b, _ = histories(target)
    result = matched(np.union1d(a, b), lambda t: fine[0](t)-coarse[0](t),
                     lambda t: fine[1](t)-coarse[1](t), slabs)
    keys = ("minimum", "maximum")
    samples = [result[k][p+"samples_s"] for k in keys for p in ("", "independent_")]
    change = check_b(samples)-check_a(samples)
    for i, k in enumerate(keys):
        result[k]["taylor_rad"] = float(change[2*i])
        result[k]["independent_taylor_rad"] = float(change[2*i+1])
    return dict(base_cells=[2*base[0], *base[1:]], target_cells=[2*target[0], *target[1:]],
                sensors=sensors, **result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=int, nargs=3, default=[2, 2, 2])
    parser.add_argument("--target", type=int, nargs=3, default=[3, 2, 2])
    parser.add_argument("--slabs", type=int, default=32)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
