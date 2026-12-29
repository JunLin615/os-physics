"""Duration above a threshold for simultaneous piecewise polynomial histories."""
from math import comb, fsum

import numpy as np


def _basis(t, degree):
    return np.column_stack([comb(degree, i)*t**i*(1-t)**(degree-i)
                            for i in range(degree+1)])


def exposure(knots_s, evaluate, degree, threshold, *, depth=20, guard=0.):
    """Bound time with at least one channel strictly above threshold.

    evaluate(times_s) returns channels by times and must be polynomial of
    at most the specified degree on each closed interval. guard is an
    absolute allowance in signal units on each fitted Bernstein coefficient.
    """
    knots = np.asarray(knots_s, float)
    if (knots.ndim != 1 or len(knots) < 2 or not np.isfinite(knots).all()
            or not np.all(np.diff(knots) > 0) or not np.isfinite(knots[-1]-knots[0])
            or not np.isfinite(threshold) or not 0 <= guard < np.inf
            or type(depth) is not int or not 0 <= depth <= 30
            or type(degree) is not int or not 1 <= degree <= 7):
        raise ValueError("check increasing times, threshold, guard, degree 1..7 and depth 0..30")
    t = (1-np.cos(np.linspace(0., np.pi, degree+1)))/2
    inverse = np.linalg.inv(_basis(t, degree))
    # Left and right de Casteljau transforms at one half.
    left = np.zeros_like(inverse)
    for i in range(degree+1):
        left[i, :i+1] = [comb(i, j)*.5**i for j in range(i+1)]
    right = left[::-1, ::-1]
    hot, undecided = [], []
    channels = None
    for a, b in zip(knots, knots[1:]):
        times = a+(b-a)*t
        times[0], times[-1] = a, b
        if np.any(np.diff(times) <= 0):
            raise ValueError("time grid cannot resolve polynomial nodes")
        data = np.asarray(evaluate(times), float)
        if channels is None:
            channels = len(data) if data.ndim == 2 else 0
        if not channels or data.shape != (channels, degree+1) or not np.isfinite(data).all():
            raise ValueError("expected finite channels by times")
        coefficients = inverse @ (data.T-threshold)
        if not np.isfinite(coefficients).all():
            raise ValueError("unrepresentable coefficient")
        stack = [(coefficients, float(b-a), depth)]
        while stack:
            c, width, levels = stack.pop()
            if np.any(c.min(axis=0) > guard):
                hot.append(width)
            elif c.max() <= -guard:
                continue
            elif not levels or (c.max() <= guard and np.any(c.min(axis=0) > -guard)):
                undecided.append(width)
            else:
                stack.extend((half @ c, width/2, levels-1) for half in (left, right))
    lower, margin = fsum(hot), fsum(undecided)
    return dict(duration_s=[lower, lower+margin], unresolved_s=margin,
                degree=degree, depth=depth, threshold=threshold, guard=guard)


def temperature_duration(times_s, temperature_K, threshold_K, *, rates_K_s=None,
                         guard_K=1e-10, depth=20, error_K=0., rate_error_K_s=0.):
    """Union of hot intervals in synchronized, named temperature records."""
    from scipy.interpolate import CubicHermiteSpline

    t = np.asarray(times_s, float)
    if (t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all() or np.any(np.diff(t) <= 0)
            or not isinstance(temperature_K, dict) or not temperature_K
            or any(not isinstance(k, str) or not k.strip() for k in temperature_K)
            or not 0 < threshold_K < np.inf):
        raise ValueError("need increasing times, named temperatures and positive Kelvin threshold")

    def matrix(data):
        if not isinstance(data, dict) or data.keys() != temperature_K.keys():
            raise ValueError("expected matching channel names")
        x = np.array([data[k] for k in temperature_K], float)
        if x.shape != (len(data), len(t)) or not np.isfinite(x).all():
            raise ValueError("one finite observation per channel and time required")
        return x

    values = matrix(temperature_K)
    if values.min() <= 0:
        raise ValueError("positive absolute temperatures required")
    if not 0 <= error_K < np.inf or not 0 <= rate_error_K_s < np.inf:
        raise ValueError("expected finite nonnegative uncertainty radii")
    if rates_K_s is None:
        if rate_error_K_s:
            raise ValueError("rate uncertainty requires rates")
        degree = 1
        traces = [lambda at, y=y: np.interp(at, t, y) for y in values]
    else:
        rates = matrix(rates_K_s)
        degree = 3
        traces = []
        for y, rate in zip(values, rates):
            spline = CubicHermiteSpline(t, y, rate)
            roots = spline.derivative().roots(extrapolate=False)
            if np.any(spline(roots[np.isfinite(roots)]) <= 0):
                raise ValueError("Hermite interpolation reaches nonpositive Kelvin")
            traces.append(spline)

    def bounds(series):
        def evaluate(at):
            return np.array([fn(at) for fn in series])

        def measure(fn):
            return exposure(t, fn, degree, threshold_K, depth=depth, guard=guard_K)

        row = measure(evaluate)
        result = {k: row[k] for k in ("duration_s", "unresolved_s")}
        if error_K or rate_error_K_s:
            def radius(at):
                # The two derivative shape functions have opposite signs.
                # Their absolute values sum to h*u*(1-u) in local time u.
                h = at[-1]-at[0]
                u = (at-at[0])/h
                return error_K + rate_error_K_s*h*u*(1-u)

            low = measure(lambda at: evaluate(at)-radius(at))
            high = measure(lambda at: evaluate(at)+radius(at))
            result["outer_duration_s"] = [low["duration_s"][0], high["duration_s"][1]]
        return result

    channels = {key: bounds([trace]) for key, trace in zip(temperature_K, traces)}
    result = dict(threshold_K=threshold_K, guard_K=guard_K, depth=depth,
                  interpolation="linear" if degree == 1 else "cubic Hermite",
                  channels=channels, union=bounds(traces))
    if error_K or rate_error_K_s:
        result.update(error_K=error_K, rate_error_K_s=rate_error_K_s)
    return result
