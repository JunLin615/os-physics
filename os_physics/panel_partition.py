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


def solve(*, source, responses_K, observations_K, response_errors_K=None, require_all=False):
    """Pure responses [solid, bead, rejected] and [low, high] by reading name.

    All readings must share the same unknown split and the same linear
    physical model. Either absolute temperatures or rises are possible if
    the intervals and pure responses use the same reference at each key.
    Unobserved rows give predictions, not additional constraints.
    Independent nonnegative absolute error radii apply per response entry.
    require_all selects splits compatible with every response realization.
    """
    if (not isinstance(source, str) or not source.strip()
            or not isinstance(responses_K, dict) or not isinstance(observations_K, dict)
            or not observations_K or observations_K.keys()-responses_K.keys()
            or any(not isinstance(k, str) or not k.strip() for k in responses_K)):
        raise ValueError("describe source and give named responses for each observed interval")
    pure = {key: _numbers(v, 3) for key, v in responses_K.items()}
    if type(require_all) is not bool:
        raise ValueError("require_all must be a boolean")
    errors = {} if response_errors_K is None else response_errors_K
    if not isinstance(errors, dict) or errors.keys()-pure.keys():
        raise ValueError("give errors for known responses only")
    extremes = {}
    for key, values in pure.items():
        radii = _numbers(errors.get(key, [0]*3), 3)
        if min(radii) < 0:
            raise ValueError("response errors must be nonnegative")
        extremes[key] = tuple(tuple(v+s*r for v, r in zip(values, radii)) for s in (-1, 1))
        if any(abs(t) > math.nextafter(math.inf, 0) for row in extremes[key] for t in row):
            raise ValueError("response bounds exceed floating range")
    # x goes to the bead, y leaves the system, 1-x-y reaches the solid.
    # Enumerate vertices of the bounded intersection exactly for the given
    # numbers. Parallel limits and feasible segments/points need no tolerance.
    limits = [(-1, 0, 0), (0, -1, 0), (1, 1, 1)]
    for key, pair in observations_K.items():
        lo, hi = _numbers(pair, 2)
        if lo > hi:
            raise ValueError("reversed reading interval")
        # Nonnegative split weights make the two corner responses exact.
        # Intersection needs lower <= hi and upper >= lo. Containment
        # reverses the corner choices without changing the observations.
        lower, upper = extremes[key]
        a, b, c = upper if require_all else lower
        limits.append((b-a, c-a, hi-a))
        a, b, c = lower if require_all else upper
        limits.append((a-b, a-c, a-lo))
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
        result["predictions_K"] = {}
        for key, corners in extremes.items():
            values = [sum(v*w for v, w in zip(row, split))
                      for row in corners for split in vertices]
            low, high = min(values), max(values)
            if key in observations_K:
                lo, hi = _numbers(observations_K[key], 2)
                low, high = max(low, lo), min(high, hi)
            result["predictions_K"][key] = _range([low, high])
    if response_errors_K is not None or require_all:
        result["require_all"] = require_all
    return result
