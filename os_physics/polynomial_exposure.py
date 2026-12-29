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
