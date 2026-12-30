"""Exact-arithmetic inversion quadrature budget for the two panel heat models."""
from fractions import Fraction as F
from math import ceil, factorial

from os_physics.panel_partition import _range


def _exp_lower(x):
    # Nonnegative argument. The omitted terms are all nonnegative.
    return sum(x**k/factorial(k) for k in range(96))


def parabolic_budget(static_K, count=24):
    """Bound panel_volume.step for exact transforms with the given energy bound."""
    if type(count) is not int or count < 1 or not 0 <= static_K < float("inf"):
        raise ValueError("use positive count and finite nonnegative static bound")
    pi, h = F(314, 100), F(8, count)
    # Integral on Re(z)=a bounded by A exp(a²)(2a+1)/(pi a²).
    # Shift v independently up and down, z=2+i v. Bound exp(1) by 2.719.
    alias = F(0)
    for a in (F(1, 4), F(7)):
        norm = F(static_K)*F(2719, 1000)**ceil(a*a)*(2*a+1)/(pi*a*a)
        alias += norm/(_exp_lower(2*pi*abs(a-2)/h)-1)
    # Include both entire endpoint weights. At 8+j h the Gaussian
    # decays at least geometrically and |z| <= 10+j h.
    ratio = 1/_exp_lower(16*h)
    tail = (2*h*F(static_K)/(4*pi*_exp_lower(F(60)))
            * (10/(1-ratio)+h*ratio/(1-ratio)**2))
    return dict(alias_K=_range([alias]), tail_K=_range([tail]),
                total_K=_range([alias+tail]))


def panel_budget():
    # K dominates .05 times the squared face trace plus .01 times
    # the squared bead temperature. Output dual norm <= 10. Load
    # norm <= sqrt(20/3+1) for calibration, <= 1 for direct steps.
    # Include both switch and delayed steps in calibration readings.
    return dict(calibration=parabolic_budget(56), pulse=parabolic_budget(10))
