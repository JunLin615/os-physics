"""Projected lower bounds with measured response fractions in disjoint bins."""
from fractions import Fraction as Q

from .base_probe_cap import _integral


def _linear_minimum(weights, low, high):
    """Exact box minimum with one shared unit mass."""
    mass = list(low)
    remaining = 1-sum(mass)
    if remaining < 0 or sum(high) < 1 or any(a > b for a, b in zip(low, high, strict=True)):
        raise ValueError("inconsistent response fractions or density cap")
    for i in sorted(range(len(weights)), key=weights.__getitem__):
        change = min(remaining, high[i]-mass[i])
        mass[i] += change
        remaining -= change
    return sum(a*b for a, b in zip(mass, weights, strict=True))


def _fraction(x, row):
    a, b, c = row
    if x >= c:
        return 1.
    if x <= a:
        return 0.
    if x <= b:
        return ((x-a)/(b-a))*((x-a)/(c-a))
    return 1-((c-x)/(c-a))*((c-x)/(c-b))


def projected_lower(bins, bounds, cap):
    """Bound a normalized area integral of a piecewise affine scalar field.

    Each bin contains (fraction of total area, three vertex values) pairs.
    Bins must partition the domain. bounds gives inclusive *mass* intervals.
    Return a rational lower bound in the same units as the vertex values.
    """
    cap = Q(cap)
    pieces = [[(Q(area), tuple(map(Q, row))) for area, row in group] for group in bins]
    if (not pieces or any(not group for group in pieces) or cap < 1
            or any(a <= 0 or len(row) != 3 for group in pieces for a, row in group)
            or sum(a for group in pieces for a, _ in group) != 1):
        raise ValueError("need a triangular partition with unit total area and cap >= 1")
    low, high = [], []
    for group, (a, b) in zip(pieces, bounds, strict=True):
        if not 0 <= Q(a) <= Q(b) <= 1:
            raise ValueError("need ordered response fractions in [0,1]")
        low.append(Q(a))
        high.append(min(Q(b), cap*sum(w for w, _ in group)))
    _linear_minimum([0]*len(low), low, high)

    # Choose thresholds approximately. The final certificate holds for
    # any finite choice, including ties or an entire constant triangle.
    rows = [[(float(a*cap), sorted(map(float, row))) for a, row in group] for group in pieces]
    left = min(row[0] for group in rows for _, row in group)
    right = max(row[-1] for group in rows for _, row in group)

    def mass(i, t):
        return sum(a*_fraction(t, row) for a, row in rows[i])

    knots = sorted({x for group in pieces for _, row in group for x in row})

    def level(test):
        a, b = left, right
        for _ in range(36):
            t = .5*a+.5*b
            if test(t):
                b = t
            else:
                a = t
        # Snap a jump to the original ordinate instead of letting
        # bisection round a constant triangle into the active set.
        return next((x for x in knots if a <= x <= b), Q(b))

    lower, upper = list(map(float, low)), list(map(float, high))
    common = level(lambda t: sum(min(b, max(a, mass(i, t)))
                                 for i, (a, b) in enumerate(zip(lower, upper, strict=True))) >= 1)
    levels = []
    for i, (a, b) in enumerate(zip(lower, upper, strict=True)):
        proposed = mass(i, float(common))
        if proposed < a or proposed > b:
            target = min(b, max(a, proposed))
            levels.append(level(lambda t: mass(i, t) >= target))
        else:
            levels.append(common)
    loss = sum(w*_integral(row, t) for group, t in zip(pieces, levels, strict=True)
               for w, row in group)
    return _linear_minimum(levels, low, high)-cap*loss
