"""Exact-input geometry sensitivity of a synthetic free axial coupon."""
import argparse
from fractions import Fraction as Q
import json
from math import inf, nextafter

from benchmarks.replay_gap_energy import _upper_root


def envelope(length_m, width_m, normal_x, gap_m, offset_m, slope_m):
    """Common half-width for y and z gap slopes in centered face coordinates."""
    low, high = map(Q, length_m)
    narrow, wide = map(Q, width_m)
    a, b = map(Q, normal_x)
    center, radius, slope = map(Q, (gap_m, offset_m, slope_m))
    if not (0 < low <= high and 0 < narrow <= wide and 0 < a <= b <= 1
            and min(radius, slope) >= 0 and center >= radius+2*slope):
        raise ValueError("require ordered positive dimensions, unit-normal range and nonnegative gaps")
    modulus, spring, strain = 70*10**9, 5*10**12, Q(1, 5000)

    def compliance(x, n):
        return Q(1, spring)+n*n*x/modulus

    def flat(x, n, width, gap):
        return width**2*max(Q(0), n*x*strain-gap)/compliance(x, n)

    def down(x):
        return max(0., nextafter(float(x), -inf))

    def up(x):
        return nextafter(float(x), inf) if x else 0.

    # The mean axial test gives a lower bound at every slope, sharp at zero.
    # For the upper bound use elastic energy and maximize over pressure SD.
    d = b*high*strain-center+radius
    c = compliance(low, a)
    variance = 2*slope**2/3
    root = Q(_upper_root(d*d+c*spring*variance))
    # Positive flat pressure increases with length. In normal component n
    # its derivative has sign strain*(E/k-L*n²)+2*gap*n, with one
    # positive zero (a maximum). Therefore a minimum is at an endpoint.
    lower = min(flat(low, n, narrow, center+radius) for n in (a, b))
    upper = wide**2*(d+root)/(2*c) if d+2*slope > 0 else Q(0)
    small = flat(low, a, narrow, center+radius)
    large = flat(high, b, wide, center-radius)
    return dict(compression_N=[down(lower), up(upper)],
                flat_low_N=[down(small), up(small)], flat_high_N=[down(large), up(large)])


def study(size_um, normal_ppm):
    dx, dn = Q(str(size_um))/10**6, Q(str(normal_ppm))/10**6
    def pair(x, r):
        return [x-r, x+r]
    return envelope(pair(Q(1, 50), dx), pair(Q(1, 100), dx), pair(Q(3, 5), dn),
                    Q(23, 10**7), Q(5, 10**8), Q(5, 10**8))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--size-um", default="1")
    parser.add_argument("--normal-ppm", default="10")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
