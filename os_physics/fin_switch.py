"""Exposure averages for gain and pole changes within a harmonic run."""
from bisect import bisect_right
from cmath import exp
from math import expm1, isfinite, pi, sin


def _number(x):
    if type(x) not in (float, int) or not isfinite(x):
        raise ValueError("use finite real numbers")
    return float(x)


def window_response(frequency_Hz, windows_s, switches_s, settings):
    """Return complex averages for unit exp(2πift) input, in physical time.

    Each (gain, tau_s) drives tau*y' + y = gain*x, initially periodic.
    At a switch the output is continuous unless the new tau is zero,
    in which case the filter passes the scaled input directly.
    Multiply by the complex input amplitude and take the real part.
    """
    f = _number(frequency_Hz)
    cuts = list(map(_number, switches_s))
    if f <= 0 or any(b <= a for a,b in zip(cuts, cuts[1:])):
        raise ValueError("need positive frequency and increasing switches")
    s = 2j*pi*f
    poles = []
    for gain,tau in settings:
        g,t = _number(gain),_number(tau)
        if g <= 0 or t < 0:
            raise ValueError("need positive gain and nonnegative filter time")
        poles.append((g/(1+s*t),t))
    if len(poles) != len(cuts)+1:
        raise ValueError("need initial settings and one pair per switch")

    # In segment i the homogeneous correction decays from correction[i]
    # at cuts[i-1]. The first segment extends to negative infinity.
    correction = [0j]
    for i,time in enumerate(cuts):
        before,tau = poles[i]
        after,new_tau = poles[i+1]
        carry = correction[i]*exp(-(time-cuts[i-1])/tau) if i and tau else 0j
        jump = (before-after)*exp(s*time)
        correction.append(jump+carry if new_tau else 0j)

    result = []
    for start,end in windows_s:
        a,b = _number(start),_number(end)
        if a >= b:
            raise ValueError("need positive window lengths")
        mean = 0j
        i = bisect_right(cuts,a)
        left = a
        while left < b:
            right = min(b,cuts[i]) if i < len(cuts) else b
            h = right-left
            steady,tau = poles[i]
            angle = pi*f*h
            piece = steady*exp(s*(left+h/2))*(sin(angle)/angle if angle else 1.)
            if i and tau:
                u = h/tau
                piece += correction[i]*exp(-(left-cuts[i-1])/tau)*(
                    -expm1(-u)/u if u else 1.)
            mean += piece*(h/(b-a))
            left = right
            i += 1
        result.append(mean)
    return result


def ramp_response(frequency_Hz, windows_s, knots_s, settings, subdivisions):
    """Approximate complex window means under linear gain and pole-time drift.

    Hold endpoint settings outside the knots. Start in periodic steady state.
    Use positive time constants and a midpoint staircase on each changing
    interval. Refine subdivisions independently to check integration error.
    """
    if type(subdivisions) is not int or subdivisions < 1:
        raise ValueError("need a positive integer subdivision count")
    knots = list(map(_number, knots_s))
    values = [(_number(g), _number(t)) for g, t in settings]
    if not knots or len(knots) != len(values):
        raise ValueError("need one gain and time constant per knot")
    if any(g <= 0 or t <= 0 for g, t in values):
        raise ValueError("continuous drift requires positive gain and time constant")
    cuts = []
    holds = [values[0]]
    for i, (a, b) in enumerate(zip(knots, knots[1:])):
        if a >= b or not isfinite(b-a):
            raise ValueError("need increasing knots with finite spacing")
        first, last = values[i:i+2]
        # A preceding ramp ends exactly at a, even for a long plateau.
        count = subdivisions if first != last else 1
        for k in range(count):
            left = a + (b-a)*(k/count)
            if left >= b or (cuts and left <= cuts[-1]):
                raise ValueError("ramp subdivision times are indistinguishable")
            cuts.append(left)
            u = (k+.5)/count
            holds.append(tuple((1-u)*x + u*y for x, y in zip(first, last)))
    cuts.append(knots[-1])
    holds.append(values[-1])
    return window_response(frequency_Hz, windows_s, cuts, holds)
