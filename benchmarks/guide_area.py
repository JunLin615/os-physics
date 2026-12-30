"""Energy costs of misclassifying contact on the ideal guide end."""
from fractions import Fraction as Q

from .guide_airy import bisect, controls_of


def affordable(items, budget):
    """Upper bound measure by buying the cheapest fractions of bins first."""
    area = Q()
    for price, width in sorted(items):
        if price*width > budget:
            return area+budget/price
        area += width
        budget -= price*width
    return area


def bins(z, t, width, depth):
    if not depth:
        yield min(z), max(z), min(t), width
        return
    for a, b in zip(bisect(z), bisect(t)):
        yield from bins(a, b, width/2, depth-1)


def contact_area(panels, gap, depth):
    """Return lower/upper fractions of face area with strictly positive pressure."""
    if type(depth) is not int or depth < 0 or gap < 0:
        raise ValueError("nonnegative depth and gap required")
    if any(w <= 0 for w, *_ in panels) or sum(w for w, *_ in panels) != 1:
        raise ValueError("positive widths must partition the face")
    result = []
    for sign in (1, -1):
        active, inactive = [], []
        unknown = Q()
        for width, end, total, _ in panels:
            z, t = sign*end, sign*total
            z[0] -= 1
            t[0] -= 1
            for lo, hi, q, w in bins(controls_of(z), controls_of(t), width, depth):
                if lo > 0:
                    # If the exact side is open, both axial and spring
                    # costs pay z², and dual pressure pays b².
                    active.append((2*lo**2+(max(Q(), q)/2)**2, w))
                elif hi < 0:
                    # If exact pressure is positive, axial strain alone
                    # must move the end through the missing distance.
                    inactive.append((hi**2, w))
                elif gap == 0 and hi <= 0:
                    # Zero gap forces equality almost everywhere.
                    inactive.append((Q(1), w))
                else:
                    unknown += w
        a = sum((w for _, w in active), Q())
        missed = affordable(active, gap)
        extra = affordable(inactive, gap)
        result.append(dict(active_fraction=[a-missed, a+unknown+extra],
                           trial_fraction=[a, a+unknown],
                           disagreement_upper=unknown+affordable(active+inactive, gap)))
    return result
