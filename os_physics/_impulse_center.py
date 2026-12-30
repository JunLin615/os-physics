"""First moments of normal impulse on a fixed triangular stop surface."""
from fractions import Fraction as Q
from itertools import combinations

from .contact_range import _envelopes, _PIECES, _ratio, contact_weights


def _nodes(points):
    return list(points)+[tuple((a+b)/2 for a, b in zip(x, y)) for x, y in combinations(points, 2)]


def barycentric(approach, gap, depth, node_error, gap_error):
    """Mean positive penetration times each nonnegative P1 shape on a P2 face."""
    corners = _nodes([tuple(Q(i == j) for j in range(3)) for i in range(3)])
    pairs = list(_envelopes(approach, gap, node_error, gap_error))
    cells = [(0, 1, 2)] if len(pairs) == 1 else _PIECES
    result = [[Q(0), Q(0)] for _ in range(3)]
    for ids, (low, high) in zip(cells, pairs, strict=True):
        shapes = _nodes([corners[i] for i in ids])
        a = contact_weights(low, depth=depth)
        b = a if low == high else contact_weights(high, depth=depth)
        for i in range(3):
            for side, values in enumerate((a, b)):
                value = sum(point[i]*v[side] for point, v in zip(shapes, values))
                result[i][side] += max(Q(0), value)/len(cells)
    return result


def average_weights(first, last, panels, depth):
    """Midpoint and trapezoid on each nonnegative barycentric weight."""
    result = [[Q(0), Q(0)] for _ in range(3)]
    for j in range(2*panels+1):
        t = Q(j, 2*panels)
        trace = [(1-t)*x+t*y for x, y in zip(first["approach_m"], last["approach_m"])]
        weights = barycentric(trace, first["gap_m"], depth, first["node_error_m"], first["gap_error_m"])
        side = 1-j%2
        scale = _ratio(first["spring_N_m"])/panels
        if j in (0, 2*panels):
            scale /= 2
        for i in range(3):
            result[i][side] += scale*weights[i][side]
    return result


def centroid(weights, impulse):
    """Extremize a weighted coordinate over vertex boxes with a total constraint."""
    if impulse[0] <= 0:
        return None
    minimum = sum(a for a, b in weights.values())
    maximum = sum(b for a, b in weights.values())
    lo, hi = max(minimum, impulse[0]), min(maximum, impulse[1])
    if lo > hi:
        raise ArithmeticError("inconsistent vertex and total impulse bounds")

    def extreme(axis, largest):
        items = sorted(((_ratio(x[axis]), a, b) for x, (a, b) in weights.items()), reverse=largest)
        mass = minimum
        moment = sum(x*a for x, a, b in items)
        candidates = []
        for x, a, b in items:
            end = mass+b-a
            # Between changes of marginal vertex the quotient is monotone.
            for q in (max(lo, mass), min(hi, end)):
                if mass <= q <= end and lo <= q <= hi:
                    candidates.append((moment+x*(q-mass))/q)
            mass, moment = end, moment+x*(b-a)
            if mass >= hi:
                break
        return (max if largest else min)(candidates)
    return [[extreme(i, False), extreme(i, True)] for i in range(3)]
