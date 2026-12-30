"""Separate bead and uniform lead storage using independent span thermometry."""
from cmath import sqrt, tanh
from math import isfinite, pi, sin

from .fin_loaded import _positive, _array


def _line(x, side=0.):
    if not side and x < .001:
        return complex(1+x*x/45-x**4/4725, x/3-2*x**3/945)
    z = sqrt(side+1j*x)
    return z/tanh(z)


def _bracket(target, side):
    if target <= _line(0.,side).real:
        return 0., 0.
    lo, hi = 0., 1.
    while _line(hi,side).real < target:
        hi *= 2
        if not isfinite(hi):
            raise ArithmeticError("wire time scale exceeds numeric range")
    for _ in range(80):
        mid = (lo+hi)/2
        if _line(mid,side).real < target:
            lo = mid
        else:
            hi = mid
    return lo, hi


def _side(pair):
    a,b = _array([0.,0.] if pair is None else pair).tolist()
    if not 0 <= a <= b:
        raise ValueError("expected ordered nonnegative lateral-to-axial conductance ratio")
    return a,b


def solve(*, lead_W_K, dc_ratio, ac_ratio, frequency_Hz, relative_clock_s=0.,
          side_ratio=None):
    """Enclose positive contact g, wire C>=0 and bead C>0. Both ratios use S/B."""
    b0, b1 = _array(lead_W_K).tolist()
    r0, r1 = _array(dc_ratio).tolist()
    real, imag, radius = _array(ac_ratio).tolist()
    omega = 2*pi*_positive(frequency_Hz)
    timing = _positive(relative_clock_s, zero=True)
    if not 0 < b0 <= b1 or r0 > r1 or radius < 0:
        raise ValueError("need ordered positive conductance, ordered DC and nonnegative AC radius")
    a,b = _side(side_ratio)
    if r1 <= 1:
        return dict(status="inconsistent_dc")
    if r0 <= 1:
        return dict(status="unresolved_dc")
    side = (a+b)/2
    lower, upper = _line(0.,a).real, _line(0.,b).real
    result = dict(contact_W_K=[b0*lower/(r1-1), b1*upper/(r0-1)])
    # S/B can rotate as a whole under relative clock error.
    ratio = complex(real, imag)
    radius += 2*abs(ratio)*sin(min(pi, omega*timing)/2)
    low, high = lower/(r1-1), upper/(r0-1)
    centre = (ratio-1)*((low+high)/2)
    uncertainty = radius*high + abs(ratio-1)*(high-low)/2
    # |dF/dside| <= 1/3 also at nonzero frequency.
    uncertainty += (b-a)/6
    if centre.real+uncertainty < _line(0.,side).real:
        return dict(result, status="inconsistent_wire")
    x0 = _bracket(centre.real-uncertainty,side)[0]
    x1 = _bracket(centre.real+uncertainty,side)[1]
    result["lead_capacity_J_K"] = [b0*x0/omega, b1*x1/omega]
    # |d Im(line)/dx| <= 1/3, Im(line) >= 0.
    mid = _line((x0+x1)/2,side).imag
    half = (x1-x0)/6
    y0 = centre.imag-uncertainty-mid-half
    y1 = centre.imag+uncertainty-max(0.,mid-half)
    if y1 <= 0:
        return dict(result, status="inconsistent_bead")
    result["bead_capacity_J_K"] = [b0*max(0.,y0)/omega, b1*y1/omega]
    return dict(result, status="outer_bounds")
