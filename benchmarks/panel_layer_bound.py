"""Bracket grid sampling bias by exponential chord areas and the lagged window kernel."""
import argparse
import json

import numpy as np

from benchmarks.panel_layer_null import spectrum


def _kernel(t):
    """Weight per second of an instantaneous input at t, in the fixed window."""
    return np.exp(-max(.09-t, 0.)/.01)*(-np.expm1(-max(.11-max(t, .09), 0.)/.01))/.02


def _gap(z):
    """Mean of the straight chord minus exp(-z*u) over the unit interval."""
    z = np.asarray(z, float)
    small = np.minimum(z, .01)
    polynomial = small**2*(1/12-small*(1/24-small*(1/80-small*(1/360-small/2016))))
    return np.where(z < .01, polynomial, 1+(.5+1/z)*np.expm1(-z))


def bracket(nx, ny, denominator, steps, outer=(0., 1.), parts=1):
    if min(steps, parts) < 1 or not 0 <= outer[0] <= outer[1] <= 1:
        raise ValueError("require positive counts and ordered sensitivities in [0,1]")
    rate, zones = spectrum(nx, ny, denominator)
    h = .1/steps
    z = rate*h
    # Integrate the error of the ORIGINAL chord over each subinterval.
    # Its difference from the local chord is linear with known endpoint values.
    local = _gap(z/parts)
    change = np.expm1(-z)
    left = np.zeros_like(z)
    areas = []
    for j in range(parts):
        u, v = j/parts, (j+1)/parts
        right = v*change-np.expm1(-v*z)
        areas.append((h/parts)*(.5*(left+right)+np.exp(-u*z)*local))
        left = right
    centre = np.zeros_like(z)
    radius = np.zeros_like(z)
    for start, factor in ((0., -1.), (.1, -np.expm1(-.1*rate))):
        for i in range(steps):
            if start+i*h >= .11:
                break
            amplitude = factor*np.exp(-i*z)
            for j, area in enumerate(areas):
                a, b = start+(i+j/parts)*h, start+(i+(j+1)/parts)*h
                lower, upper = sorted((_kernel(a), _kernel(b)))
                if a < .09 < b:
                    upper = _kernel(.09)
                centre += .5*(upper+lower)*amplitude*area
                radius += .5*(upper-lower)*abs(amplitude)*area
    bounds = []
    for w in outer:
        modes = (1-w)*zones[0]+w*zones[1]
        value, error = (modes*centre).sum(), (abs(modes)*radius).sum()
        bounds.append([1e6*(value-error), 1e6*(value+error)])
    return dict(nx=nx, ny=ny, steps=steps, parts=parts, outer=list(outer),
                depth_m=.01/denominator, endpoints_uK=bounds,
                sampling_uK=[min(r[0] for r in bounds), max(r[1] for r in bounds)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nx", type=int, default=256)
    p.add_argument("--ny", type=int, default=20)
    p.add_argument("--denominator", type=int, default=16)
    p.add_argument("--steps", type=int, nargs="+", default=[4, 16, 64])
    p.add_argument("--parts", type=int, default=16)
    p.add_argument("--outer", type=float, nargs=2, default=[0., 1.])
    a = p.parse_args()
    for n in a.steps:
        print(json.dumps(bracket(a.nx, a.ny, a.denominator, n, a.outer, a.parts), allow_nan=False))
