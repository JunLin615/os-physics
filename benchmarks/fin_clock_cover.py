"""Enclose decimal and binary clock limits and avoid gaps between siblings."""
from fractions import Fraction as Q

import numpy as np

from benchmarks.fin_clock_lp import _round


def _bounds():
    for lo, hi in ((".10", ".14"), ("0", "40"), ("-.5", ".5")):
        yield (Q(lo), Q(float(lo))), (Q(hi), Q(float(hi)))


def feasible(point):
    """Round inwards so a trial belongs to both versions of the domain."""
    return np.array([np.clip(x, _round(max(lo), 1), _round(min(hi), -1))
                     for x, (lo, hi) in zip(point, _bounds(), strict=True)])


def _cover(a, b):
    centre = float((a+b)/2)
    return centre, _round(max(Q(centre)-a, b-Q(centre)), 1)


def root():
    """Round outwards for necessary conditions on the whole closed domain."""
    return np.array([_cover(min(lo), max(hi)) for lo, hi in _bounds()]).T.copy()


def children(centre, radius, axis):
    c, r = Q(centre[axis]), Q(radius[axis])
    for lo, hi in ((c-r, c), (c, c+r)):
        x, half = centre.copy(), radius.copy()
        x[axis], half[axis] = _cover(lo, hi)
        if half[axis] >= radius[axis]:
            raise ArithmeticError("timing box too narrow to bisect")
        yield x, half
