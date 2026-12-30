"""Feasible heating fractions from bounded readings in a fixed linear model."""
from fractions import Fraction
from itertools import combinations
import math


def _numbers(values, count):
    if (not isinstance(values, (tuple, list)) or len(values) != count or any(
            type(x) not in (float, int) or not math.isfinite(x) for x in values)):
        raise ValueError(f"expected {count} finite numbers")
    return tuple(map(Fraction, values))


def _range(values):
    lo, hi = min(values), max(values)
    a, b = float(lo), float(hi)
    return [math.nextafter(a, -math.inf) if a > lo else a,
            math.nextafter(b, math.inf) if b < hi else b]


def solve(*, source, responses_K, observations_K):
    """Pure responses [solid, bead, rejected] and [low, high] by reading name.

    All readings must share the same unknown split and the same linear
    physical model. Either absolute temperatures or rises are possible if
    the intervals and pure responses use the same reference at each key.
    Unobserved rows give predictions, not additional constraints.
    """
    if (not isinstance(source, str) or not source.strip()
            or not isinstance(responses_K, dict) or not isinstance(observations_K, dict)
            or not observations_K or observations_K.keys()-responses_K.keys()
            or any(not isinstance(k, str) or not k.strip() for k in responses_K)):
        raise ValueError("describe source and give named responses for each observed interval")
    pure = {key: _numbers(v, 3) for key, v in responses_K.items()}
    # x goes to the bead, y leaves the system, 1-x-y reaches the solid.
    # Enumerate vertices of the bounded intersection exactly for the given
    # numbers. Parallel limits and feasible segments/points need no tolerance.
    limits = [(-1, 0, 0), (0, -1, 0), (1, 1, 1)]
    for key, pair in observations_K.items():
        lo, hi = _numbers(pair, 2)
        if lo > hi:
            raise ValueError("reversed reading interval")
        a, b, c = pure[key]
        limits.extend(((b-a, c-a, hi-a), (a-b, a-c, a-lo)))
    vertices = set()
    for (a, b, c), (d, e, f) in combinations(limits, 2):
        determinant = Fraction(a*e-b*d)
        if not determinant:
            continue
        x, y = (c*e-b*f)/determinant, (a*f-c*d)/determinant
        if all(p*x+q*y <= r for p, q, r in limits):
            vertices.add((1-x-y, x, y))
    result = dict(source=source, observed=list(observations_K), feasible=bool(vertices),
                  vertices=[[float(v) for v in row] for row in sorted(vertices)])
    if vertices:
        result["fractions"] = dict(zip(("solid", "bead", "rejected"), map(_range, zip(*vertices))))
        result["predictions_K"] = {
            key: _range([sum(v*w for v, w in zip(row, split)) for split in vertices])
            for key, row in pure.items()}
    return result
