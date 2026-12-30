"""Thermal projection error from a nonzero left-equation residual."""
from fractions import Fraction as Q
from math import isqrt

from .pulse_reference import _decay, _number, _outward, mode_history


def _factor(matrix, n, *, strict):
    """Exact unpivoted LDL. Zero pivots of a PSD Schur complement have zero columns."""
    a = [list(map(_number, row)) for row in matrix]
    if len(a) != n or any(len(row) != n for row in a) or any(
            a[i][j] != a[j][i] for i in range(n) for j in range(i)):
        raise ValueError("exactly symmetric full matrices required")
    for j in range(n):
        d = a[j][j]
        if d < 0 or (not d and (strict or any(row[j] for row in a[j+1:]))):
            raise ValueError("positive definite capacity and passive conductance required")
        if d:
            for i in range(j+1, n):
                a[i][j] /= d
                for k in range(j+1, n):
                    a[i][k] -= a[i][j]*a[j][k]
    return a


def _root(x):
    scale = 1 << 120
    k = isqrt(int(x*scale**2))
    return Q(k+(k*k < x*scale**2), scale)


def _dual(factor, row):
    """Upper bound on sqrt(row C^-1 row^T)."""
    y = []
    for l, value in zip(factor, row, strict=True):
        y.append(value-sum(x*z for x, z in zip(l, y)))
    return _root(sum(x*x/factor[i][i] for i, x in enumerate(y)))


def history(capacity, initial, segments, spec):
    """Bound true energy and segment integral around a scalar surrogate."""
    if set(spec)-{"weights", "rates_per_s", "shared", "shared_history"} or "weights" not in spec:
        raise ValueError("provide weights and rates_per_s with optional sharing")
    weights = tuple(map(_number, spec["weights"]))
    rates = tuple(map(_number, spec["rates_per_s"]))
    n = len(initial)
    if not any(weights) or len(weights) != n or len(rates) != len(segments) or min(rates) < 0:
        raise ValueError("nonzero weights and a nonnegative rate for each segment required")
    factor = _factor(capacity, n, strict=True)

    def dot(a, b):
        return sum(_number(x)*_number(y) for x, y in zip(a, b, strict=True))

    mass = [dot(weights, col) for col in zip(*capacity)]
    size = _root(sum(_number(x)*dot(row, initial) for x, row in zip(initial, capacity)))
    error = Q()
    budgets, scalar = [], []
    for s, k in zip(segments, rates):
        K = s["conductance_W_K"]
        _factor(K, n, strict=False)
        residual = [dot(weights, col)-k*c for col, c in zip(zip(*K), mass)]
        norm = _dual(factor, residual)
        t = _number(s["duration_s"])
        pulses = s["impulses_J"]
        size += sum(_dual(factor, list(map(_number, q))) for q in pulses)
        forcing = norm*size
        lo, hi = _decay(k*t)
        first = min(t, (1-lo)/k) if k else t
        second = min(t*t/2, (k*t-1+hi)/(k*k)) if k else t*t/2
        integral = error*first+forcing*second
        error = error*hi+forcing*first
        budgets.append((error, integral, forcing))
        scalar.append(dict(s, conductance_W_K=[[k]], impulses_J=[[dot(weights, q)] for q in pulses]))

    flags = {key: spec[key] for key in ("shared", "shared_history") if key in spec}
    reference = mode_history([[1]], [dot(mass, initial)], scalar, dict(weights=[1], **flags))
    result = []
    for row, (end, area, power) in zip(reference, budgets, strict=True):
        def expand(key, radius):
            a, b = row[key]
            return list(_outward((Q(a)-radius, Q(b)+radius)))
        result.append(dict(surrogate=row, residual_power_upper_W=_outward((0, power))[1],
                           end_error_upper_J=_outward((0, end))[1],
                           integral_error_upper_J_s=_outward((0, area))[1],
                           end_range_J=expand("end_range_J", end),
                           integral_range_J_s=expand("integral_range_J_s", area)))
    return result
