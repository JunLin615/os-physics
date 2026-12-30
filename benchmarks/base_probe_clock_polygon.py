"""Optimize the common-clock chord envelopes of two instantaneous contrasts."""
from fractions import Fraction as Q

from os_physics.modal_reduction import waveform_range
from .base_probe_gap import upward


def _split(polygon, axis, cut):
    """Cut a convex polygon only when both children have interior."""
    if not min(p[axis] for p in polygon) < cut < max(p[axis] for p in polygon):
        return [polygon]
    left, right = [], []
    for p, q in zip(polygon, polygon[1:]+polygon[:1]):
        a, b = p[axis]-cut, q[axis]-cut
        if a <= 0:
            left.append(p)
        if a >= 0:
            right.append(p)
        if a*b < 0:
            point = tuple(x+(y-x)*a/(a-b) for x, y in zip(p, q))
            left.append(point)
            right.append(point)
    return [left, right]


def _arc(lo, hi, evaluate):
    # Recover a + b*u - c*u² on the interval using exact point ranges.
    a, m, z = evaluate(lo), evaluate((lo+hi)/2), evaluate(hi)
    c = 2*(2*m-a-z)
    if c < 0:
        raise ArithmeticError("expected a concave chord envelope")
    return a, z-a+c, c


def _maximum(vertices, arcs):
    def value(point):
        return sum(a+u*(b-c*u) for u, (a, b, c) in zip(point, arcs))

    candidates = [(value(v), v) for v in vertices]
    for p, q in zip(vertices, vertices[1:]+vertices[:1]):
        curvature = sum(c*(x-y)**2 for x, y, (_, _, c) in zip(p, q, arcs))
        if curvature:
            u = (value(q)-value(p)+curvature)/(2*curvature)
            if 0 < u < 1:
                v = tuple(x+u*(y-x) for x, y in zip(p, q))
                candidates.append((value(v), v))
    # A flat direction always permits a maximum on the boundary.
    if all(c for _, _, c in arcs):
        x, y = (b/(2*c) for _, b, c in arcs)
        if all((q[0]-p[0])*(y-p[1]) >= (q[1]-p[1])*(x-p[0])
               for p, q in zip(vertices, vertices[1:]+vertices[:1])):
            candidates.append((value((x, y)), (x, y)))
    return max(candidates)


def clock_polygon(a, b, labels):
    """Extrema over the full ±100 ppm, 0 to 20 µs rectangle.

    Map the clock rectangle into the two physical start times. Split at
    every knot of either trace in either coordinate. On each polygon the
    upper envelopes of both signs are sums of two concave quadratics.
    """
    x, y = map(Q, labels)
    if not 0 <= x < y:
        raise ValueError("two increasing nonnegative start labels required")

    def pair(rate, offset):
        return rate*x+offset, rate*y+offset

    low, high, shift = Q(9999, 10000), Q(10001, 10000), Q(1, 50000)
    # Positive orientation in the plane of physical times.
    polygons = [[pair(low, 0), pair(low, shift), pair(high, shift), pair(high, 0)]]
    knots = sorted({Q(t) for wave in (a, b) for t in wave["times_s"]})
    for axis in range(2):
        for cut in knots:
            polygons = [piece for poly in polygons for piece in _split(poly, axis, cut)]

    def reading(t):
        return waveform_range([a, b], [1, -1], (t, t))["range_m"]

    def upper(sign):
        options = []
        for poly in polygons:
            box = [(min(axis), max(axis)) for axis in zip(*poly)]
            vertices = [tuple((t-l)/(h-l) for t, (l, h) in zip(p, box)) for p in poly]
            arcs = [_arc(l, h, lambda t: s*reading(t)[s > 0])
                    for (l, h), s in zip(box, (-sign, sign))]
            bound, at = _maximum(vertices, arcs)
            options.append((bound, tuple(l+u*(h-l) for (l, h), u in zip(box, at))))
        bound, (first, second) = max(options)
        rate = (second-first)/(y-x)
        offset = first-rate*x
        if not low <= rate <= high or not 0 <= offset <= shift:
            raise ArithmeticError("clock outside feasible domain")
        p, q = reading(first)
        r, s = reading(second)
        if bound != (s-p if sign > 0 else q-r):
            raise ArithmeticError("clock replay disagrees with envelope")
        return bound, dict(rate_ppm=str((rate-1)*10**6), offset_us=str(offset*10**6),
                           change_pm=[-upward((q-r)*10**12), upward((s-p)*10**12)])

    negative, lower = upper(-1)
    positive, upper_clock = upper(1)
    return dict(polygons=len(polygons), lower_clock=lower, upper_clock=upper_clock,
                change_pm=[-upward(negative*10**12), upward(positive*10**12)])
