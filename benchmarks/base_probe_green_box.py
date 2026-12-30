"""Rational integration of the single-front damped Green comparison."""
from fractions import Fraction as Q
from functools import cache
import json
from math import comb, factorial, isqrt

import numpy as np

from .base_probe_gap import root_upper, upward
from .base_probe_wave_drag import ACCEL, DRAG, EDGES, INITIAL, TAU, TIMES, green

D = Q(DRAG)
T = Q(EDGES[-1])
BITS = 150


def exponential(x):
    """Center and radius for exp(-x), x between zero and 64."""
    if not 0 <= x <= 64:
        raise ValueError("exponential range")
    if not x:
        return Q(1), Q(0)
    p = Q(1)
    for i in range(30, 0, -1):
        p = 1-p*x/(64*i)
    error = Q(1, factorial(31))
    scale = 2**BITS
    lo = (p-error)*scale//1
    hi = -(-(p+error)*scale//1)
    for _ in range(6):
        lo = lo**2//scale
        hi = -(-hi**2//scale)
    return Q(lo+hi, 2*scale), Q(hi-lo, 2*scale)


@cache
def kernels(speed2):
    """Polynomials in age for the bulk response and the first reflected front."""
    delay2 = Q(3, 25)**2/speed2
    scale = 2**BITS
    delay = Q(isqrt(delay2*scale**2//1), scale)
    if not T < 3*delay or D*T > 1:
        raise ValueError("requires a single front and dT at most one")
    bulk = [Q(0)]+[-(-D)**j/(D*factorial(j)) for j in range(1, 21)]
    beta = D/2
    integral = [Q(0)]*18
    for j in range(9):
        strength = (beta**2/4)**j/factorial(j)**2
        for p in range(j+1):
            term = strength*(-1)**p*comb(j, p)/(2*p+1)
            integral[2*j+1] += term
            integral[2*(j-p)] -= term*delay**(2*p+1)
    echo = [Q(0)]*34
    for i in range(17):
        for j, value in enumerate(integral):
            echo[i+j] -= 2*value*(-beta)**i/factorial(i)
    radial = 2*((beta*T)**2/4)**9/factorial(9)**2
    # I0 <= 2. Extending the front by at most one dyadic unit
    # costs at most four such units in the reflected kernel.
    remainder = (D*T)**21/(factorial(21)*D)+4*Q(1, scale)
    remainder += 2*T*(radial+2*(beta*T)**17/factorial(17))
    return bulk, delay, echo, remainder


def integrate(polynomial, lo, h, tau):
    """Integrate P(t) times the lagged ramp primitive from lo to h."""
    if lo >= h:
        return Q(0), Q(0)
    # J_i = integral t^i exp((t-h)/tau) dt. Integrate by parts.
    center, radius = exponential((h-lo)/tau)
    total = error = moment = allowance = Q(0)
    powers = [(h**i-lo**i)/i for i in range(1, len(polynomial)+3)]
    for i, coefficient in enumerate(polynomial):
        moment = tau*(h**i-lo**i*center-i*moment)
        allowance = tau*(lo**i*radius+i*allowance)
        area = ((h*h/2-tau*h+tau**2)*powers[i]+(tau-h)*powers[i+1]
                +powers[i+2]/2-tau**2*moment)
        total += coefficient*area
        error += abs(coefficient)*tau**2*allowance
    return total, error


def component(axis):
    bulk, delay, echo, remainder = kernels((1920, 640, 640)[axis])
    tau = Q(TAU[axis])
    initial = Q(INITIAL[axis])
    knots = list(map(Q, TIMES))
    values = list(map(Q, ACCEL[axis]))
    rates = [(values[j+1]-values[j])/(knots[j+1]-knots[j]) for j in range(len(values)-1)]
    if values[0] != 0:
        raise ValueError("pulse must start at zero")
    jumps = [rates[0]]+[rates[j]-rates[j-1] for j in range(1, len(rates))]
    previous = uncertainty = Q(0)
    result = []
    for left, right in zip(EDGES[:-1], EDGES[1:], strict=True):
        center, radius = exponential(Q(right)/tau)
        area = initial*tau*(1-center)
        error = abs(initial)*tau*radius
        for start, jump in zip(knots[:-1], jumps, strict=True):
            h = Q(right)-start
            if h <= 0:
                continue
            a, b = integrate(bulk, Q(0), h, tau)
            c, d = integrate(echo, delay, h, tau)
            area -= jump*(a+c)
            error += abs(jump)*(b+d+remainder*h**3/6)
        width = Q(right)-Q(left)
        result.append(((area-previous)/width, (error+uncertainty)/width))
        previous, uncertainty = area, error
    return result


def bounds():
    pairs = np.array([component(i) for i in range(3)], object).transpose(1, 0, 2)
    return pairs[:, :, 0], pairs[:, :, 1]


def study():
    center, radius = bounds()
    reference = green(48)
    differences = np.vectorize(Q, otypes=[object])(reference)-center
    norm = max(root_upper(sum(x*x for x in row)) for row in abs(differences)+radius)
    return dict(reference_m=reference.tolist(), radius_m=upward(radius.max()),
                difference_nm=upward(norm*10**9))


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
