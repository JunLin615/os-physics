"""Bound free axial travel from simultaneous interval thermometry on a convex profile."""
from fractions import Fraction as F
import math


def _value(x):
    if type(x) not in (float, int) or not math.isfinite(x):
        raise ValueError("expected a finite number")
    return F(x)


def _outward(x, direction):
    y = float(x)
    return math.nextafter(y, direction*math.inf) if direction*(F(y)-x) < 0 else y


def _interval(low, high):
    return [_outward(low, -1), _outward(high, 1)]


def solve(*, source, position_m, temperature_K, initial_K, alpha_per_K, gap_m):
    """Positions include both ends. Temperatures are [lower, upper] in K."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe the measurements and shape assumption")
    if (not isinstance(position_m, list) or len(position_m) < 2 or
            not isinstance(temperature_K, list) or len(position_m) != len(temperature_K)
            or not all(isinstance(pair, list) and len(pair) == 2 for pair in temperature_K)):
        raise ValueError("give one temperature interval per position including both ends")
    x = list(map(_value, position_m))
    initial, alpha, gap = map(_value, (initial_K, alpha_per_K, gap_m))
    if (x[0] or any(b <= a for a, b in zip(x, x[1:])) or initial <= 0 or alpha <= 0 or gap < 0):
        raise ValueError("check increasing positions from zero, positive initial K and expansion, nonnegative gap")
    low, high = [list(map(_value, values)) for values in zip(*temperature_K)]
    if any(not 0 < a <= b for a, b in zip(low, high)):
        raise ValueError("need positive ordered temperature intervals")
    for i in range(len(x)-1, 0, -1):
        high[i-1] = min(high[i-1], high[i])
    for i in range(1, len(x)):
        low[i] = max(low[i], low[i-1])

    # Greatest convex minorant of the nondecreasing upper readings.
    hull = []
    for k in range(len(x)):
        while len(hull) >= 2:
            i, j = hull[-2:]
            if (high[j]-high[i])*(x[k]-x[j]) < (high[k]-high[j])*(x[j]-x[i]):
                break
            hull.pop()
        hull.append(k)
    upper = F(0)
    for i, j in zip(hull, hull[1:]):
        width = x[j]-x[i]
        for k in range(i, j+1):
            if (low[k]-high[i])*width > (high[j]-high[i])*(x[k]-x[i]):
                return dict(source=source, compatible=False, conflict_index=k)
        upper += width*(high[i]+high[j])/2

    # On [a,b], Jensen at the midpoint and monotonicity permit the
    # rightmost reading at or before that midpoint. Maximize over partitions.
    best = [F(0)]
    previous = [None]
    for j in range(1, len(x)):
        candidates = []
        k = 0
        for i in range(j):
            while 2*x[k+1] <= x[i]+x[j]:
                k += 1
            candidates.append((best[i]+(x[j]-x[i])*low[k], i))
        value, index = max(candidates)
        best.append(value)
        previous.append(index)
    cuts = [len(x)-1]
    while cuts[-1]:
        cuts.append(previous[cuts[-1]])
    length = x[-1]
    minimum = alpha*(best[-1]-initial*length)
    maximum = alpha*(upper-initial*length)
    status = "below" if maximum < gap else "above" if minimum > gap else "unresolved"
    return dict(source=source, compatible=True, mean_K=_interval(best[-1]/length, upper/length),
                free_travel_m=_interval(minimum, maximum), free_overlap_m=_interval(minimum-gap, maximum-gap),
                clearance_comparison=status, upper_vertices=hull, lower_partition=cuts[::-1])
