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


def _vertices(limits, bias):
    # Solve at the intersection of three active planes by Cramer's rule.
    # A known offset fixes the third plane for every candidate.
    def det(a, b, c):
        return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
                + a[2]*(b[0]*c[1]-b[1]*c[0]))

    lo, hi = bias
    if lo == hi:
        candidates = ((*pair, (0, 0, 1, hi)) for pair in combinations(limits, 2))
    else:
        limits = limits+[(0, 0, 1, hi), (0, 0, -1, -lo)]
        candidates = combinations(limits, 3)
    vertices = set()
    for planes in candidates:
        a, b, c, rhs = zip(*planes)
        denom = Fraction(det(a, b, c))
        if not denom:
            continue
        x = det(rhs, b, c)/denom
        y = det(a, rhs, c)/denom
        offset = det(a, b, rhs)/denom
        if all(p*x+q*y+r*offset <= bound for p, q, r, bound in limits):
            vertices.add((1-x-y, x, y, offset))
    return vertices


def solve(*, source, responses_K=None, observations_K, response_errors_K=None, require_all=False,
          shared_bias_K=None, models_K=None, holdouts_K=None):
    """Pure responses [solid, bead, rejected] and [low, high] by reading name.

    All readings must share the same unknown split and the same linear
    physical model. Either absolute temperatures or rises are possible if
    the intervals and pure responses use the same reference at each key.
    Unobserved rows give predictions, not additional constraints.
    Independent nonnegative absolute error radii apply per response entry.
    shared_bias_K bounds one additive reading offset across all rows.
    require_all holds both split and offset fixed for every response realization.
    Alternatively, models_K supplies named complete response tables. Keep
    each model fixed across both training and any joint holdout check.
    """
    if models_K is not None:
        if responses_K is not None or response_errors_K is not None or require_all is not False:
            raise ValueError("supply only complete alternative tables in models_K")
        if not isinstance(models_K, dict) or not models_K or any(
                not isinstance(k, str) or not k.strip() or not isinstance(v, dict)
                for k, v in models_K.items()):
            raise ValueError("give named model tables")
        keys = next(iter(models_K.values())).keys()
        if any(table.keys() != keys for table in models_K.values()):
            raise ValueError("match reading names across models")
        if holdouts_K is not None and (not isinstance(holdouts_K, dict) or not holdouts_K
                or not isinstance(observations_K, dict) or holdouts_K.keys() & observations_K.keys()):
            raise ValueError("give distinct held-out reading names")
        results = {}
        for name, table in models_K.items():
            params = dict(source=source, responses_K=table, shared_bias_K=shared_bias_K)
            fit = solve(**params, observations_K=observations_K)
            results[name] = fit
            if holdouts_K is not None:
                fit["joint_check"] = solve(**params, observations_K={**observations_K, **holdouts_K})
        return dict(source=source, models=results,
                    feasible=any(row["feasible"] for row in results.values()))
    if holdouts_K is not None:
        raise ValueError("holdouts_K requires models_K")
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
    bias = (0, 0) if shared_bias_K is None else _numbers(shared_bias_K, 2)
    if bias[0] > bias[1]:
        raise ValueError("reversed bias interval")
    limits = [(-1, 0, 0, 0), (0, -1, 0, 0), (1, 1, 0, 1)]
    for key, pair in observations_K.items():
        lo, hi = _numbers(pair, 2)
        if lo > hi:
            raise ValueError("reversed reading interval")
        # Nonnegative split weights make the two corner responses exact.
        # Intersection needs lower <= hi and upper >= lo. Containment
        # reverses the corner choices without changing the observations.
        lower, upper = extremes[key]
        a, b, c = upper if require_all else lower
        limits.append((b-a, c-a, 1, hi-a))
        a, b, c = lower if require_all else upper
        limits.append((a-b, a-c, -1, a-lo))
    vertices = _vertices(limits, bias)
    splits = {v[:3] for v in vertices}
    result = dict(source=source, observed=list(observations_K), feasible=bool(vertices),
                  vertices=[[float(v) for v in row] for row in sorted(splits)])
    if vertices:
        result["fractions"] = dict(zip(("solid", "bead", "rejected"), map(_range, zip(*splits))))
        if shared_bias_K is not None:
            result["bias_K"] = _range([v[3] for v in vertices])
            result["joint_vertices"] = [[float(t) for t in v] for v in sorted(vertices)]
        result["predictions_K"] = {}
        for key, corners in extremes.items():
            values = [split[3]+sum(v*w for v, w in zip(row, split[:3]))
                      for row in corners for split in vertices]
            low, high = min(values), max(values)
            if key in observations_K:
                lo, hi = _numbers(observations_K[key], 2)
                low, high = max(low, lo), min(high, hi)
            result["predictions_K"][key] = _range([low, high])
    if response_errors_K is not None or require_all:
        result["require_all"] = require_all
    return result
