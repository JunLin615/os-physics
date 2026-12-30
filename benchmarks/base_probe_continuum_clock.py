"""Continuum exposure sensitivity to independent endpoint shifts under a fixed pulse."""
import argparse
from fractions import Fraction as Q
import json
from math import isqrt

from .base_probe_fan import fan


def sqrt_up(x):
    if x < 0:
        raise ValueError("nonnegative square required")
    scale = 10**18
    a = isqrt(int(x*scale**2))
    return Q(a+int(a*a < x*scale**2), scale)


def norm(pair):
    return sqrt_up(sum(x*x for x in pair))


def pulse(t):
    # Exact decimal calibration of the two synthetic logs, zero extended.
    def triangle(peak, end):
        return max(Q(0), min(t/peak, (end-t)/(end-peak)))
    return -triangle(Q(11, 1000), Q(40, 1000))/5, triangle(Q(7, 1000), Q(20, 1000))


def change(width, endpoint):
    if not 0 <= 2*endpoint < width:
        raise ValueError("require nonnegative endpoint error preserving positive width")
    knots = [Q(t, 1000) for t in (0, 7, 11, 20, 40)]

    def distance(a, b):
        return norm([x-y for x, y in zip(pulse(a), pulse(b))])

    variation = sum(distance(a, b) for a, b in zip(knots, knots[1:]))
    # L1 of the common translation derivative. Between consecutive knots
    # the acceleration difference is affine and its norm convex.
    cuts = sorted(set(knots+[t-width for t in knots]))
    values = [distance(t, t+width) for t in cuts]
    area = sum((b-a)*(u+v)/2 for a, b, u, v in zip(cuts, cuts[1:], values, values[1:]))
    common = min(variation, (area+2*endpoint*variation)/(width-2*endpoint))
    # Opposite endpoint velocities give the weight 2*theta-1.
    return common, variation/2


def study(count=9, endpoint=Q(1, 2000000)):
    endpoint = Q(endpoint)
    upper = fan(count)[0]
    factor = sqrt_up(Q(12, 5)*upper)
    rows = []
    for width in (Q(7, 1000), Q(21, 1000)):
        common, opposite = change(width, endpoint)
        bound = endpoint*factor*max(common, opposite)
        rows.append(dict(width_s=str(width), common_m_s2=str(common), opposite_m_s2=str(opposite),
                         bound_m=str(bound), approximate_nm=float(bound*10**9)))
    return dict(count=count, endpoint_s=str(endpoint), compliance_m_N=str(upper), rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--count", type=int, default=9)
    p.add_argument("--endpoint", type=Q, default=Q(1, 2000000))
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
