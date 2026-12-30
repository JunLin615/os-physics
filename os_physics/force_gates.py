"""Signed means of a nonnegative force under one uncertain trigger shift."""
from bisect import bisect_right
from fractions import Fraction as Q

from .monitor_bracket import _number, _round


def _curve(times, force, errors, upper):
    """Piecewise linear limit with possible jumps, clipped below at zero."""
    knots, values, slopes, areas = [], [], [], []
    area = Q(0)
    for a, b, u, v, e in zip(times, times[1:], force, force[1:], errors):
        x, y = (u+e, v+e) if upper else (u-e, v-e)
        points = [(a, max(Q(0), x))]
        if x*y < 0:
            points.append((a+(b-a)*x/(x-y), Q(0)))
        points.append((b, max(Q(0), y)))
        for (l, p), (r, q) in zip(points, points[1:]):
            knots.append(l)
            values.append(p)
            slopes.append((q-p)/(r-l))
            areas.append(area)
            area += (p+q)*(r-l)/2

    def primitive(t):
        i = bisect_right(knots, t)-1
        d = t-knots[i]
        return areas[i]+d*(values[i]+d*slopes[i]/2)

    return knots, primitive


def _weights(gates):
    changes = {}
    for gate in gates:
        if not isinstance(gate, list) or len(gate) != 3:
            raise ValueError("expected [start_s, end_s, signed weight]")
        a, b, w = (_number(x, True) for x in gate)
        if b <= a:
            raise ValueError("gate width must be positive")
        changes[a] = changes.get(a, 0)+w/(b-a)
        changes[b] = changes.get(b, 0)-w/(b-a)
    edges = sorted(changes)
    density = Q(0)
    for a, b in zip(edges, edges[1:]):
        density += changes[a]
        if density:
            yield a, b, density


def _extreme(curves, pieces, lo, hi, upper):
    terms = []
    cuts = {lo, hi}
    for a, b, density in pieces:
        knots, primitive = curves[(density > 0) == upper]
        for edge, weight in ((a, -density), (b, density)):
            terms.append((edge, weight, primitive))
            cuts.update(t-edge for t in knots[bisect_right(knots, lo+edge):
                                                bisect_right(knots, hi+edge)])

    def value(x):
        return sum((w*f(t+x) for t, w, f in terms), Q(0))

    choose = max if upper else min
    best = (value(lo), lo)
    ordered = sorted(cuts)
    for a, b in zip(ordered, ordered[1:]):
        u, m, v = value(a), value((a+b)/2), value(b)
        best = choose(best, (v, b))
        # Quadratic in normalized displacement along this shift interval.
        c = 2*(u+v-2*m)
        if c:
            z = (u+c-v)/(2*c)
            if 0 < z < 1:
                x = a+z*(b-a)
                best = choose(best, (value(x), x))
    return best


def solve(*, source, times_s, force_N, error_N, gates, shift_s):
    """Bound signed averages with independent per-span absolute error bands."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe the force and error source")
    if (not all(isinstance(x, list) and x for x in
                (times_s, force_N, error_N, gates, shift_s))
            or len(times_s) != len(force_N) or len(times_s) != len(error_N)+1
            or len(shift_s) != 2):
        raise ValueError("one force per knot, one error per span and two shift limits required")
    times = list(map(_number, times_s))
    force = list(map(_number, force_N))
    errors = list(map(_number, error_N))
    lo, hi = (_number(x, True) for x in shift_s)
    pieces = list(_weights(gates))
    if (any(x >= y for x, y in zip(times, times[1:])) or lo > hi
            or any(_number(a, True)+lo < times[0] or _number(b, True)+hi > times[-1]
                   for a, b, w in gates)):
        raise ValueError("require ordered times and shifts with every gate inside the record")
    curves = [_curve(times, force, errors, upper) for upper in (False, True)]
    low, high = [_extreme(curves, pieces, lo, hi, upper) for upper in (False, True)]
    return dict(source=source, range_N=[_round(low[0], -1), _round(high[0])],
                envelope_shift_s=[float(low[1]), float(high[1])])
