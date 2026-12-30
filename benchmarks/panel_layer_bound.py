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


def schedule(steps, graded):
    if type(steps) is not int or steps < 1 or (graded and steps < 2):
        raise ValueError("use positive steps, at least two when grading")
    if graded:
        hot = .1*np.sin(.5*np.pi*np.arange(steps+1)/steps)**2
        cold = np.r_[.01*(np.arange(steps)/(steps-1))**2, .1]
    else:
        hot = cold = np.linspace(0., .1, steps+1)
    hot[-1] = .1
    return hot, cold


def model(nx, ny, denominator, steps, graded):
    from benchmarks.panel_layer_pulse import pulse
    hot, cold = schedule(steps, graded)
    data = pulse(nx, ny, denominator, steps)
    data["times_s"] = np.r_[hot, .1+cold[1:]].tolist()
    return data


def _areas(rate, h, parts):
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
    return areas


def bracket(nx, ny, denominator, steps, outer=(0., 1.), parts=1, *, graded=False):
    if type(parts) is not int or parts < 1 or not 0 <= outer[0] <= outer[1] <= 1:
        raise ValueError("require positive counts and ordered sensitivities in [0,1]")
    hot, cold = schedule(steps, graded)
    rate, zones = spectrum(nx, ny, denominator)
    fixed = None if graded else _areas(rate, .1/steps, parts)
    phases = []
    for start, factor, times in ((0., -1., hot), (.1, -np.expm1(-.1*rate), cold)):
        centre = np.zeros_like(rate)
        radius = np.zeros_like(rate)
        for i in range(steps):
            if start+times[i] >= .11:
                break
            h = times[i+1]-times[i]
            areas = _areas(rate, h, parts) if graded else fixed
            amplitude = factor*np.exp(-rate*times[i])
            for j, area in enumerate(areas):
                a, b = start+times[i]+j*h/parts, start+times[i]+(j+1)*h/parts
                lower, upper = sorted((_kernel(a), _kernel(b)))
                if a < .09 < b:
                    upper = _kernel(.09)
                centre += .5*(upper+lower)*amplitude*area
                radius += .5*(upper-lower)*abs(amplitude)*area
        phases.append((centre, radius))
    bounds, absolute = [], []
    for w in outer:
        modes = (1-w)*zones[0]+w*zones[1]
        signed = [(modes*c).sum() for c, _ in phases]
        value = sum(signed)
        error = sum((abs(modes)*r).sum() for _, r in phases)
        absolute.append(1e6*(sum(map(abs, signed))+error))
        bounds.append([1e6*(value-error), 1e6*(value+error)])
    return dict(nx=nx, ny=ny, steps=steps, parts=parts, outer=list(outer),
                graded=graded, phase_absolute_upper_uK=max(absolute),
                depth_m=.01/denominator, endpoints_uK=bounds,
                sampling_uK=[min(r[0] for r in bounds), max(r[1] for r in bounds)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nx", type=int, default=256)
    p.add_argument("--ny", type=int, default=20)
    p.add_argument("--denominator", type=int, default=16)
    p.add_argument("--steps", type=int, nargs="+", default=[4, 16, 64])
    p.add_argument("--emit", action="store_true")
    p.add_argument("--graded", action="store_true")
    p.add_argument("--parts", type=int, default=16)
    p.add_argument("--outer", type=float, nargs=2, default=[0., 1.])
    a = p.parse_args()
    if a.emit and len(a.steps) != 1:
        p.error("--emit requires one value for --steps")
    for n in a.steps:
        data = (model(a.nx, a.ny, a.denominator, n, a.graded) if a.emit else
                bracket(a.nx, a.ny, a.denominator, n, a.outer, a.parts, graded=a.graded))
        print(json.dumps(data, allow_nan=False))
