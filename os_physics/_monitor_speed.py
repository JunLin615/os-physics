"""Rational checks for a joint speed and acceleration bound on shutter bias."""
from fractions import Fraction as Q

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import diags, vstack

from .monitor_bracket import _area, _round


def _grid(pieces, panels):
    cuts = sorted({x for a, b, w in pieces for x in (a, b)})
    for a, b in zip(cuts, cuts[1:]):
        def tail(t):
            # Include impulses at b, exclude impulses at a.
            return sum(w if u >= b else 0 if v <= a else w*(v-t)/(v-u)
                       for u, v, w in pieces)
        f, g = tail(a), tail(b)
        h = (b-a)/panels
        for i in range(panels):
            yield h, f+(g-f)*i/panels, f+(g-f)*(i+1)/panels


def joint(pieces, panels, speed, acc, depth):
    """Enclose sup |integral of signed exposure against common translation|."""
    if type(panels) is not int or panels < 1:
        raise ValueError("positive integer speed_panels required")
    if speed == 0 or acc == 0:
        # Bracket weights annihilate affine translations.
        return Q(0), Q(0)
    grid = list(_grid(pieces, panels))
    n = len(grid)
    rows = [(h*(2*f+g)/6, h*(f+2*g)/6) for h, f, g in grid]
    c = [Q(0)]*(n+1)
    for i, (left, right) in enumerate(rows):
        c[i] += left
        c[i+1] += right
    scale = max(map(abs, c)) or Q(1)
    D = diags([-1., 1.], [0, 1], shape=(n, n+1))
    limits = [float(min(2, acc*h/speed)) for h, f, g in grid]
    result = linprog([-float(x/scale) for x in c], A_ub=vstack((D, -D)),
                     b_ub=limits*2, bounds=(-1., 1.), method="highs")
    if not result.success:
        raise ArithmeticError("could not propose speed and acceleration witnesses")
    # Repair the proposed lower witness in rational arithmetic.
    v = []
    for i, value in enumerate(result.x):
        lo, hi = -speed, speed
        if i:
            d = grid[i-1][0]*acc
            lo, hi = max(lo, v[-1]-d), min(hi, v[-1]+d)
        v.append(min(hi, max(lo, speed*Q(float(value)))))
    lower = abs(sum(a*b for a, b in zip(c, v)))
    # Any dual vector y works. Leave c-D.T y on the velocity nodes.
    # The signed tail integral minus its linear-velocity coefficient
    # plus y multiplies acceleration throughout each interval.
    dual = result.ineqlin.marginals
    area = Q(0)
    for i, ((h, f, g), (left, right)) in enumerate(zip(grid, rows)):
        y = scale*Q(float(dual[n+i]-dual[i]))
        c[i] += y
        c[i+1] -= y
        area += _area(left+y, h*g/2-right+y, y-right, h, depth)[1]
    upper = speed*sum(map(abs, c))+acc*area
    if lower > upper:
        raise ArithmeticError("inconsistent shutter bias bounds")
    return lower, upper


def tighten(pieces, panels, speed, acc, depth, bounds, length, radius):
    lower, upper = joint(pieces, panels, speed, acc, depth)
    best = min(upper, bounds["curvature"])
    return dict(joint_nominal_sup_rad=[_round(lower/length, -1), _round(best/length)]), (
        radius-bounds["curvature"]+best)
