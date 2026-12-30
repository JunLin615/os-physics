"""Assemble signed clock constraints at fixed filter and material hull inputs."""
from fractions import Fraction as Q

import numpy as np

from benchmarks.fin_clock_lp import _round
from benchmarks.fin_clock_space import _sqrt


def _abs(z):
    return _sqrt(Q(z.real)**2+Q(z.imag)**2)


def _norm(values):
    return _sqrt(sum(x*x for x in values))


def _drive(z, span, delta, change, limit):
    # The offsets drop out of the projected nominal two-column system.
    x, y = list(map(Q, z.real)), list(map(Q, -z.imag))
    for group in (0, 1):
        ids = np.flatnonzero(span == group)
        for col in (x, y):
            mean = sum(col[i] for i in ids)/len(ids)
            for i in ids:
                col[i] -= mean
    xx, xy, yy = (sum(a*b for a, b in zip(u, v)) for u, v in ((x, x), (x, y), (y, y)))
    det = xx*yy-xy**2
    if det <= 0:
        raise ArithmeticError("unidentifiable clock drive")
    # Project the known residual through the left inverse exactly.
    dx, dy = (sum(a*b for a, b in zip(u, delta)) for u in (x, y))
    centre = _norm((yy*dx-xy*dy, xx*dy-xy*dx))/det
    # Largest eigenvalue of the inverse Gram matrix.
    inverse = _sqrt((xx+yy+_sqrt((xx-yy)**2+4*xy**2))/(2*det))
    cost = inverse*_norm(change)
    if cost >= 1:
        raise ArithmeticError("box too large to constrain drive")
    return (centre+inverse*_sqrt(Q(len(z)))*Q(limit)+cost)/(1-cost)


def assemble(rows, z, span, readings, limit, change, error, shifts=None, tail=None):
    """Round both RHS arrays upward after absorbing corner-column errors."""
    delta = [Q(r)*10**6-Q(v.real) for r, v in zip(readings, z, strict=True)]
    total, base = [], []
    for i, value in enumerate(z):
        variation, allowance = Q(change[i]), Q(error[i])
        if shifts is not None:
            eta = max(map(_abs, shifts[i]))+Q(tail[i])
            allowance += Q(tail[i])*_abs(value)+eta*variation
            variation += eta*(_abs(value)+variation)
            # One shared convex combination. Bound only the largest
            # rounding discrepancy in this row.
            allowance += max(abs(Q(value.real)*Q(s.real)-Q(value.imag)*Q(s.imag)-Q(a))
                             for s, a in zip(shifts[i], rows[i, 11:], strict=True))
        total.append(variation)
        base.append(allowance)
    radius = _drive(z, span, delta, total, limit)
    return [np.array([_round(b+radius*t+sign*d, 1) for b, t, d in zip(base, total, delta)])
            for sign in (1, -1)]
