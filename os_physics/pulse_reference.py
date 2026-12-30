"""Rational finite-pulse controls for an initially cold scalar thermal node."""
from fractions import Fraction as Q

from .elastic_roundoff import _number


def _decay(x):
    """Bracket exp(-x) for nonnegative rational x."""
    scale = 1 << 256
    if x >= 256:
        return Q(), Q(1,scale)  # e > 2
    squares = 0
    while 2*x > 1:
        x /= 2
        squares += 1
    term = upper = Q(1)
    for j in range(1, 51):
        term *= -x/j
        upper += term
    lower = upper-term
    # Odd/even alternating sums bracket the reduced exponential.
    # Round outward between squarings to limit denominator growth.
    for _ in range(squares):
        lower = Q((lower*lower*scale)//1,scale)
        upper = Q(-((-upper*upper*scale)//1),scale)
    return lower,upper


def scalar_pulse(capacity_J_K, conductance_W_K, energy_J, duration_s,
                 support_s, offset_s, max_rate_per_s):
    """Bracket endpoint and integrated temperature rise at both extremal pulses.

    The pulse has fixed total heat, time centroid, support and an upper
    bound on normalized density. Return fractions for the represented data.
    Each witness contains its actual powered windows and two bracketing pairs.
    """
    c,k,q,t,m,r = map(_number,(capacity_J_K,conductance_W_K,energy_J,
                               duration_s,offset_s,max_rate_per_s))
    a,b = map(_number,support_s)
    if c <= 0 or k < 0 or q < 0 or r <= 0 or not 0 <= a < b <= t:
        raise ValueError("expected positive capacity and rate, nonnegative heat and conductance, valid support")
    width = 1/r
    if not a+width/2 <= m <= b-width/2:
        raise ValueError("infeasible energy centroid or support")
    gap = b-a-width
    late = (m-a-width/2)/gap if gap else Q()

    def evaluate(windows):
        spans = tuple((u,v) for u,v in windows if u < v)
        if not k:
            end = (q/c,)*2
            integral = (q*(t-m)/c,)*2
        else:
            low = high = Q()
            for u,v in spans:
                left = _decay((t-u)*k/c)
                right = _decay((t-v)*k/c)
                low += right[0]-left[1]
                high += right[1]-left[0]
            end = max(Q(),low*q*r/k), min(q/c,high*q*r/k)
            integral = tuple((q-c*x)/k for x in reversed(end))
        return dict(windows_s=spans,end_K=end,integral_K_s=integral)

    return dict(center=evaluate([(m-width/2,m+width/2)]),
                edges=evaluate([(a,a+(1-late)*width),(b-late*width,b)]))


def outward_range(witnesses, field):
    """Return binary64 endpoints enclosing both witness brackets."""
    import math

    low = min(witnesses[key][field][0] for key in ("center","edges"))
    high = max(witnesses[key][field][1] for key in ("center","edges"))
    a,b = float(low),float(high)
    if Q(a) > low:
        a = math.nextafter(a,-math.inf)
    if Q(b) < high:
        b = math.nextafter(b,math.inf)
    if not math.isfinite(b):
        raise OverflowError("upper endpoint exceeds finite binary64 range")
    return a,b
