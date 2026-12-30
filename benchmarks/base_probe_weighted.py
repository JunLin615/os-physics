"""Uniform weighted impulse norms for the fixed Rayleigh model and 5 ms lag."""
from fractions import Fraction as Q
from math import ceil

from .base_probe_continuum_clock import sqrt_up


def gain(rate):
    """Upper bound in 1/s, checked over all positive squared frequencies x."""
    if type(rate) is not int or rate < 0:
        raise ValueError("nonnegative integral exponential rate required")
    k = 200+rate
    # Shift s -> s+rate. Then a=a0+a1*x and b=x+rate*(d+rate).
    # b+k*a+k²=c0+c1*x. Drop x/b <= 1, bound the remaining ratio.
    a0, a1 = 20+2*rate, Q(1, 10000)
    c0, c1 = rate*(20+rate)+k*(a0+k), 1+(rate+k)*a1

    def positive(g):
        aa = g*k*a1*c1-20000*a1
        bb = g*k*(a0*c1+a1*c0)-20000*(k+a0)
        cc = g*k*a0*c0
        return aa > 0 and (bb >= 0 or bb**2 < 4*aa*cc)

    lo, hi = 0, 1
    while not positive(hi):
        lo, hi = hi, 2*hi
    while hi-lo > 1:
        mid = (lo+hi)//2
        if positive(mid):
            hi = mid
        else:
            lo = mid
    return hi


def compare(compliance, history, h):
    """At closure shift the squared residual by exp(2*rate*age), rounded up."""
    if (not history or not isinstance(h, Q) or not 0 < h <= Q(1, 1000)
            or any(not isinstance(v, Q) or v < 0 for v in history)
            or any(not isinstance(v, Q) or v < 0 for v in compliance)):
        raise ValueError("require work on regular positive steps up to 1 ms")
    reports = []
    scale = 10**36
    for rate in (0, 5, 10, 15, 20, 25, 30, 40, 50, 75, 100, 125, 150, 200, 250, 300, 400):
        g = gain(rate)
        # For 0 <= x <= .8 an odd alternating partial sum bounds exp(-x) below.
        x = 2*rate*h
        term = lower = Q(1)
        for n in range(1, 20):
            term *= -x/n
            lower += term
        energy = Q(0)
        for step in history:
            energy = Q(ceil((energy+step)*scale/lower), scale)
        radii = [sqrt_up(c*energy*g) for c in compliance]
        reports.append(dict(rate_per_s=rate, gain_per_s=g, weighted_work_J_s=str(energy),
                            radius_m=list(map(str, radii))))
    return reports
