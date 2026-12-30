"""Bound a scalar affine sensor observation under a peak sensitivity cap."""
from fractions import Fraction as Q

from .base_probe_cap import _integral
from .modal_gate_box import _exact


def _mass(row, level):
    """Area fraction of the closed sublevel set, including any flat face."""
    a, b, c = row
    if level >= c:
        return Q(1)
    if level <= a:
        return Q()
    if level <= b:
        return (level-a)**2/((b-a)*(c-a))
    return 1-(c-level)**2/((c-a)*(c-b))


def capped_minimum(areas, values, cap, *, steps=64):
    """Bracket the least weighted mean and give a feasible response.

    Use triangle area fractions summing to one and three signed field
    values per triangle. The response density is nonnegative with unit
    mean and peak no greater than cap. All arithmetic uses fractions.
    The returned trial density equals cap times a mixture of two closed
    sublevel indicators, or just the upper indicator when its weight is 1.
    """
    cap = _exact(cap)
    if cap < 1 or type(steps) is not int or steps < 0:
        raise ValueError("cap >= 1 and nonnegative integer steps required")
    areas = list(map(_exact, areas))
    rows = [sorted(map(_exact, row)) for row in values]
    if (sum(areas) != 1 or min(areas) <= 0 or len(rows) != len(areas)
            or any(len(row) != 3 for row in rows)):
        raise ValueError("positive unit area partition and three values per triangle required")

    def mass(t):
        return sum(w*_mass(row, t) for w, row in zip(areas, rows, strict=True))

    def loss(t):
        return sum(w*_integral(row, t) for w, row in zip(areas, rows, strict=True))

    # A closed sublevel at the minimum can already be too large.
    # Start strictly below it, including when the whole field is flat.
    low = min(row[0] for row in rows)
    high = max(row[-1] for row in rows)
    low -= high-low or 1
    target = 1/cap
    for _ in range(steps):
        t = (low+high)/2
        if mass(t) < target:
            low = t
        else:
            high = t
    a, b = mass(low), mass(high)
    blend = (target-a)/(b-a)
    left, right = loss(low), loss(high)
    lower = max(low-cap*left, high-cap*right)
    upper = cap*((1-blend)*(low*a-left)+blend*(high*b-right))
    return dict(minimum=(lower, upper), levels=(low, high), upper_weight=blend,
                sublevel_areas=(a, b))
