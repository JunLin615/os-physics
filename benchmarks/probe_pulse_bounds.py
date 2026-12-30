"""Bound age integration and lag variation for the independent strip calculation."""
import argparse
import json
import math

import numpy as np
from scipy.special import erfc, roots_legendre

from .probe_pulse_images import depth_mean, folded_mean, settings


def estimate(start, end, tau, order=16, cutoff=1e-12):
    """Bound exact-integral minus quadrature, excluding floating errors."""
    if (not 1e-18 <= cutoff < end-.1 < start < .1 < end <= .12 or not .001 <= tau <= .01
            or type(order) is not int or order < 1):
        raise ValueError("check cutoff, shutter, lag and quadrature order")
    # Split each analytic piece with half width <= radius / 3.
    edges = [cutoff]
    for stop in (end-.1, start, end):
        while edges[-1] < stop:
            left = edges[-1]
            edges.append(min(stop, left+min(left, 2*tau)/3))
    half = np.diff(edges)/2
    mid = np.array(edges[:-1])+half
    radius = np.minimum(mid/2, tau)
    ratio = half/radius
    # Cauchy bound on the full reflected integrand, not on its finite approximation.
    envelope = (64*2/math.sqrt(3))*3*(end+tau*(2+math.e))/(end-start)
    quadrature = float(4*envelope*(half@(ratio**(2*order)/(1-ratio))))
    nodes, weights = roots_legendre(order)
    age = mid[:, None]+half[:, None]*nodes
    sigma = np.sqrt(.2*age)
    h = 1/64
    spatial = folded_mean(sigma)*(depth_mean(sigma, h, h)+depth_mean(sigma, h, h/2))

    def primitive(x):
        x = np.maximum(0., x)
        return x+tau*np.expm1(-x/tau)

    shutter = primitive(end-age)-primitive(start-age)-primitive(end-age-.1)
    value = float(half@((spatial*shutter)@weights)/(end-start))
    # Omitted axial images and lateral ramp corners only at real quadrature nodes.
    s = math.sqrt(.2*end)
    axial = 64*erfc((2-2*h)/(math.sqrt(2)*s))
    lateral = 256*s*math.sqrt(2/math.pi)*math.exp(-.5*(3/s)**2)
    images = float(end*(axial+lateral))
    return dict(rise_K=value, panels=len(half), quadrature_K=quadrature,
                images_K=images, early_K=64*cutoff)


def study(order=16):
    rows = []
    for a, b, lags, box in settings():
        total = error = drift = 0.
        paths = []
        for weight, tau, scale, (lo, hi) in zip(
                (.75, .25), lags, (.0025, .0045), box, strict=True):
            path = estimate(a, b, tau, order)
            paths.append(path)
            total += weight*path["rise_K"]
            error += weight*sum(path[k] for k in ("quadrature_K", "images_K", "early_K"))
            # Unit exponential density has log-lag derivative of L1 norm 2/e.
            distance = max(abs(math.log(x*scale/tau)) for x in (lo, hi))
            drift += weight*6.4*(2/math.e)*distance
        low, high = total-error-drift, total+error+drift
        rows.append(dict(window_s=[a, b], paths=paths, numerical_K=error,
                         lag_K=drift, rise_K=[low, high], centre_K=total,
                         sign=1 if low > .4772665 else -1 if high < .4772665 else 0))
    if not rows:
        return dict(unresolved="no shared-reading witness")
    return dict(order=order, rows=rows, opposite={r["sign"] for r in rows} == {-1, 1})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--order", type=int, default=16)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
