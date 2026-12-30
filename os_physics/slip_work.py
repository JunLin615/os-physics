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


def _refine(a, slope, dv, vmax, zlo, zhi, start, lo, hi, panels, profile=None):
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
            if profile is not None:
                profile.append((left, y, max(Q(0), zlo-slope), high-slope))
        zlo, zhi = Q(_round(low, -1)), min(vmax, Q(_round(high)))
    return small, large


def _bounds(s, v, a, b, k, lo, hi, panels, profile=None):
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
    if profile is not None and max(lo, left) < min(hi, right):
        profile.append((max(lo, left), min(hi, right), Q(0), vmax-slope))
    if (panels > 1 or profile is not None) and a and right < hi:
        least = min(a+slope*left, a+slope*right)
        zhi = min(vmax, slope+R/least+(right-left)*dv/least) if least else vmax
        low, high = _refine(a, slope, dv, vmax, slope+lower, zhi, right, lo, hi, panels, profile)
        high += (vmax-slope)*(area(left)-area(right))
        bounds = max(bounds[0], low/k), min(bounds[1], high/k)
    elif profile is not None and not a:
        profile.append((lo, hi, max(Q(0), lower), vmax-slope))
    return bounds, (left, right)


def _interval(pair):
    return [_round(pair[0], -1), _round(pair[1])]


def _timing(profile, a, b, k, bounds, work=None, observation=None):
    """First moment and normalized centroid without dividing by uncertain work."""
    if not bounds[1]:
        return dict(first_moment_J_m2=[0., 0.], centroid=None)
    slope = b-a
    # Bound integral (t-x) dW by selecting the flow endpoints separately
    # on each side of x. Precompute prefix sums at all panel boundaries.
    from bisect import bisect_right
    edges = []
    table = [(Q(0),)*4]

    def integrals(l, r, low, high):
        c, d = a+slope*l, a+slope*r
        mass = (r-l)*(c+d)/2
        first = l*mass+(r-l)**2*(c+2*d)/6
        return mass*low, mass*high, first*low, first*high

    for row in profile:
        edges.append(row[1])
        table.append(tuple(x+y for x, y in zip(table[-1], integrals(*row))))
    total = table[-1]

    def extreme(x, upper):
        i = bisect_right(edges, x)
        left, _, small, large = profile[i]
        prefix = tuple(u+v for u, v in zip(table[i], integrals(left, x, small, large)))
        j = int(upper)
        mass = prefix[1-j]+total[j]-prefix[j]
        first = prefix[3-j]+total[2+j]-prefix[2+j]
        return mass, first

    def locate(upper):
        lo, hi = profile[0][0], profile[-1][1]
        for _ in range(54):
            x = (lo+hi)/2
            mass, first = extreme(x, upper)
            # A zero residual might come from the identically zero measure.
            if first > x*mass or (upper and first == x*mass):
                lo = x
            else:
                hi = x
        return hi if upper else lo

    centroid = locate(False), locate(True)
    result = dict(first_moment_J_m2=_interval((total[2]/k, total[3]/k)),
                  centroid=_interval(centroid))
    if work is None and observation is None:
        return result

    field = "observed_work_centroid" if observation is not None else "fixed_work_centroid"
    targets = (work*k, work*k) if observation is None else tuple(x*k for x in observation)
    if not (0 < targets[0] <= targets[1] and total[0] <= targets[0] <= targets[1] <= total[1]):
        raise ArithmeticError("inconsistent work and panel capacities")

    # At either capacity endpoint the density is fixed almost everywhere.
    if targets[0] == targets[1] and targets[0] in total[:2]:
        target = targets[0]
        mean = total[2+total[:2].index(target)]/target
        result[field] = _interval((mean, mean))
        return result

    def constrained(upper):
        # Every cut bounds the centroid by x + extremum integral(t-x)dW / M.
        # The weakest value over positive M occurs at a mass endpoint.
        # Search near both endpoint optima and retain the strongest valid cut.
        best = centroid[upper]
        for target in dict.fromkeys(targets):
            lo, hi = profile[0][0], profile[-1][1]
            for _ in range(54):
                x = (lo+hi)/2
                mass, first = extreme(x, upper)
                residual = first-x*mass
                divisor = targets[0] if (residual > 0) == upper else targets[1]
                value = x+residual/divisor
                best = (min if upper else max)(best, value)
                if mass == target:
                    break
                if (mass < target) != upper:
                    lo = x
                else:
                    hi = x
        return best

    result[field] = _interval((constrained(False), constrained(True)))
    return result


def solve(*, initial_Pa, change_Pa, cap_Pa, stiffness_Pa_m, interval, work_J_m2=None,
          panels=1, timing=False, observed_J_m2=None):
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
    observation = None if observed_J_m2 is None else pair(observed_J_m2)
    if observation is not None and (work is not None or not 0 < observation[0] <= observation[1]):
        raise ValueError("expected positive ordered observation instead of exact work")
    if (min(a, b) < 0 or k <= 0 or not 0 <= lo < hi <= 1 or work is not None and work < 0):
        raise ValueError("nonnegative caps and work, positive stiffness and ordered fractions required")
    if type(timing) is not bool:
        raise ValueError("timing must be boolean")
    profile = [] if timing else None
    result = _bounds(pair(initial_Pa), pair(change_Pa), a, b, k, lo, hi, panels, profile)
    if result is None:
        return dict(status="outside_initial_disk")
    bounds, onset = result
    status = ("uncompared" if work is None else "below" if work < bounds[0]
              else "above" if work > bounds[1] else "within")
    if observation is not None:
        left, right = max(observation[0], bounds[0]), min(observation[1], bounds[1])
        status = ("below" if observation[1] < bounds[0] else
                  "above" if observation[0] > bounds[1] else "overlap")
        observation = (left, right) if left <= right else None
    return dict(status=status, onset=None if onset is None else _interval(onset),
                work_range_J_m2=_interval(bounds),
                **(_timing(profile, a, b, k, bounds, work if status == "within" and work else None,
                           observation)
                   if timing else {}))
