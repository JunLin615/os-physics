"""Independent heat-kernel check of two synthetic pulse exposures."""
import argparse
from fractions import Fraction
import json
import math

import numpy as np
from scipy.special import ndtr, roots_legendre

from .probe_common_extra import study as calibration


def folded_mean(sigma, lo=.55, hi=.95, images=3):
    """Mean y−1/2 over a strip after reflection at both insulated edges."""
    def ramp(x):
        z = x/sigma
        return ((x*x+sigma*sigma)*ndtr(z)+x*sigma*np.exp(-.5*z*z)/math.sqrt(2*math.pi))/2

    value = (lo+hi-1)/2
    for k in range(images):
        # Continue the ramp at the left and right edges with slope jumps ±2.
        value += 2*(-1)**k*(ramp(-lo-k)-ramp(-hi-k)
                             -ramp(hi-1-k)+ramp(lo-1-k))/(hi-lo)
    return value


def depth_mean(sigma, source, sensor):
    """Fold the source at the insulated face, ignoring the distant sink."""
    def primitive(x):
        z = x/sigma
        return x*ndtr(z)+sigma*np.exp(-.5*z*z)/math.sqrt(2*math.pi)
    return (primitive(source+sensor)-primitive(source-sensor)-sensor)/(source*sensor)


def exposure(start, end, tau, order=48, images=3):
    if not (0 < start < .1 < end <= .12 and 0 < tau < math.inf
            and type(order) is int and order > 0 and type(images) is int and images > 0):
        raise ValueError("check shutter, lag, quadrature order and image count")
    nodes, weights = roots_legendre(order)
    h = 1/64

    def primitive(x):
        x = np.maximum(0., x)
        return x+tau*np.expm1(-x/tau)

    value = 0.
    edges = np.sqrt([0., end-.1, start, end])
    for left, right in zip(edges[:-1], edges[1:]):
        root = left+(right-left)*(1+nodes)/2
        age = root**2
        sigma = math.sqrt(.2)*root
        spatial = folded_mean(sigma, images=images)*(
            depth_mean(sigma, h, h)+depth_mean(sigma, h, h/2))
        shutter = primitive(end-age)-primitive(start-age)-primitive(end-age-.1)
        value += (right-left)*np.dot(weights, root*spatial*shutter)
    return float(value/(end-start))


def settings():
    fit = calibration(shift_s=4e-9, fast_ppm=.01, slow_ppm=.01)
    if fit["status"] != "ambiguous":
        return
    for box, witness in zip(fit["lag_boxes"], fit["witnesses"], strict=True):
        a, b = [float(Fraction(t)*Fraction(witness["rate"])+Fraction(witness["shift_s"]))
                for t in (.09, .11)]
        lags = [tau*(lo+hi)/2 for tau, (lo, hi) in zip((.0025, .0045), box, strict=True)]
        yield a, b, lags, box


def study(order=48, images=3):
    rows = []
    for a, b, lags, _ in settings():
        fast, slow = [exposure(a, b, tau, order, images) for tau in lags]
        rise = .75*fast+.25*slow
        rows.append(dict(window_s=[a, b], lag_s=lags, rise_K=rise,
                         margin_K=rise-.4772665))
    if not rows:
        return dict(unresolved="no shared-reading witness")
    return dict(order=order, images=images, centres=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--order", type=int, default=48)
    p.add_argument("--images", type=int, default=3)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
