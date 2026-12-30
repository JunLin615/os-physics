"""Rational bounds for the *assembled* clock LP, excluding assembly error."""
from fractions import Fraction as Q
import math

from os_physics.elastic_roundoff import _dot, _solve


def _orthogonal(rows, proposal):
    """Annihilate the free drive and offset columns by exact projection."""
    columns = list(zip(*rows, strict=True))
    gram = [[_dot(x, y) for y in columns] for x in columns]
    rhs = [_dot(x, proposal) for x in columns]
    try:
        coef, = _solve(gram, [rhs])
    except ValueError:  # Dependent free columns. Zero is still a valid dual.
        return [Q()]*len(rows)
    return [d-_dot(x, coef) for x, d in zip(rows, proposal, strict=True)]


def _round(value, sign):
    result = float(value)
    if sign*(Q(result)-value) < 0:
        return math.nextafter(result, math.copysign(math.inf, sign))
    return result


def bracket(system, slack, half, opt, *, band=None):
    """Rebuild primal and dual candidates for two signed systems of rows."""
    widths = list(map(Q, half))
    point = list(map(Q, opt.x[:-1]))
    point[8:11] = [max(-r, min(r, x)) for x, r in zip(point[8:11], widths, strict=True)]
    if len(point) > 11:
        weights = [max(Q(), x) for x in point[11:]]
        total = sum(weights)
        point[11:] = [x/total if total else Q(1, len(weights)) for x in weights]

    if band is not None:
        from benchmarks.fin_clock_partition import restrict, minimum
        point[11:] = restrict(point[11:], band)

    upper = cost = norm = Q()
    normal = [Q()]*len(point)
    start = 0
    for i in (0, 1):
        pos, neg = system[2*i:2*i+2]
        rows = [list(map(Q, row)) for row in pos]
        if any(x != -Q(y) for row, other in zip(rows, neg, strict=True)
               for x, y in zip(row, other, strict=True)):
            raise ValueError("expected opposite clock rows")
        n = len(rows)
        dual = list(map(Q, opt.ineqlin.marginals[start:start+2*n]))
        start += 2*n
        signed = _orthogonal([x[4*i:4*i+4] for x in rows],
                             [b-a for a, b in zip(dual[:n], dual[n:], strict=True)])
        for row, d, a, b in zip(rows, signed, *slack[2*i:2*i+2], strict=True):
            value = _dot(row, point)
            upper = max(upper, value-Q(a), -value-Q(b))
            norm += abs(d)
            cost -= abs(d)*Q(a if d > 0 else b)
            for j, x in enumerate(row):
                normal[j] += d*x
    if any(normal[:8]):
        raise ArithmeticError("nonzero coefficient on an unbounded variable")
    # Minimize the weighted inequality over the clock box and the simplex.
    cost -= _dot(widths, list(map(abs, normal[8:11])))
    cost += min(normal[11:], default=Q()) if band is None else minimum(normal[11:], band)
    lower = max(Q(), cost/norm) if norm else Q()
    if lower > upper:
        raise ArithmeticError("inconsistent rational clock bounds")
    return _round(lower, -1), _round(upper, 1)
