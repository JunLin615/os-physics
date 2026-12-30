"""Rational work bounds on a subinterval of one affine Coulomb stroke."""
from fractions import Fraction as Q
import math

from .monitor_bracket import _round


def _root(x):
    """Rational brackets using integer square roots with relative scaling."""
    if not x:
        return Q(0), Q(0)
    shift = max(0, (x.denominator.bit_length()-x.numerator.bit_length())//2)
    unit = 1 << (128+shift)
    n = math.isqrt(int(x*unit**2))
    return Q(n, unit), Q(n+(n*n != x*unit**2), unit)


def _refine(a, slope, dv, vmax, zlo, zhi, start, lo, hi, panels):
    """Bracket z = trial increment dotted with the sliding normal."""
    small = large = Q(0)
    for i in range(panels):
        x = start+(hi-start)*i/panels
        y = start+(hi-start)*(i+1)/panels
        c, d = a+slope*x, a+slope*y
        # On [x,y], z is monotone and z' = (dv-z²)/cap.
        # A first bound on its speed encloses the entire step.
        high = min(vmax, zhi+(y-x)*dv/min(c,d)) if min(c,d) else vmax
        distance = max(Q(0), zlo, -high)
        low = zlo+(y-x)*max(Q(0), dv-max(abs(zlo), abs(high))**2)/max(c,d)
        if min(c,d):
            high = min(high, zhi+(y-x)*(dv-distance**2)/min(c,d))
        left = max(x, lo)
        if left < y:
            mass = (y-left)*(a+slope*(left+y)/2)
            small += mass*max(Q(0), zlo-slope)
            large += mass*(high-slope)
        zlo, zhi = Q(_round(low, -1)), min(vmax, Q(_round(high)))
    return small, large


def _bounds(s, v, a, b, k, lo, hi, panels):
    c = sum(x*x for x in s)-a*a
    if c > 0:
        return None
    dv = sum(x*x for x in v)
    slope = b-a
    A = dv-slope*slope
    B = sum(x*y for x,y in zip(s,v))-a*slope
    if A+2*B+c <= 0:
        # Convexity of norm minus affine radius rules out interior exit.
        return (Q(0), Q(0)), None
    vmin, vmax = _root(dv)
    if a == 0:
        left = right = Q(0)
        lower = vmin-slope
    else:
        # At first outward crossing, cap times the outward flow is
        # A*t+B = sqrt(B^2-A*c). No rounded onset enters this test.
        r, R = _root(B*B-A*c)
        if A:
            left, right = sorted(((r-B)/A, (R-B)/A))
            left, right = max(Q(0), left), min(Q(1), right)
        else:
            left = right = -c/(2*B)
        cap = max(a+slope*left, a+slope*right)
        lower = r/cap

    def area(start):
        t = max(lo, start)
        return max(Q(0), hi-t)*(a+slope*(hi+t)/2)

    # The sliding direction's projection onto v cannot decrease,
    # since its derivative is the squared transverse speed / cap.
    bounds = max(Q(0), lower)*area(right)/k, (vmax-slope)*area(left)/k
    if panels > 1 and a and right < hi:
        least = min(a+slope*left, a+slope*right)
        zhi = min(vmax, slope+R/least+(right-left)*dv/least) if least else vmax
        low, high = _refine(a, slope, dv, vmax, slope+lower, zhi, right, lo, hi, panels)
        high += (vmax-slope)*(area(left)-area(right))
        bounds = max(bounds[0], low/k), min(bounds[1], high/k)
    return bounds, (left, right)


def _interval(pair):
    return [_round(pair[0], -1), _round(pair[1])]


def solve(*, initial_Pa, change_Pa, cap_Pa, stiffness_Pa_m, interval, work_J_m2=None, panels=1):
    """Check recorded work against a necessary interval for this stroke."""
    def number(x):
        if type(x) not in (float, int) or not math.isfinite(x):
            raise ValueError("expected finite numbers")
        return Q(x)

    def pair(row):
        if not isinstance(row, list) or len(row) != 2:
            raise ValueError("expected a pair of numbers")
        return tuple(map(number, row))

    if type(panels) is not int or panels < 1:
        raise ValueError("positive integer panel count required")
    a, b = pair(cap_Pa)
    lo, hi = pair(interval)
    k = number(stiffness_Pa_m)
    work = None if work_J_m2 is None else number(work_J_m2)
    if (min(a, b) < 0 or k <= 0 or not 0 <= lo < hi <= 1 or work is not None and work < 0):
        raise ValueError("nonnegative caps and work, positive stiffness and ordered fractions required")
    result = _bounds(pair(initial_Pa), pair(change_Pa), a, b, k, lo, hi, panels)
    if result is None:
        return dict(status="outside_initial_disk")
    bounds, onset = result
    status = ("uncompared" if work is None else "below" if work < bounds[0]
              else "above" if work > bounds[1] else "within")
    return dict(status=status, onset=None if onset is None else _interval(onset),
                work_range_J_m2=_interval(bounds))
