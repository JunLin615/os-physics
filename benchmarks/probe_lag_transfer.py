"""Carry shared lag calibration into a synthetic thin-layer heat pulse."""
import argparse
import json

import numpy as np

from os_physics._grid_probes import _window_weights
from os_physics.probe_step import solve
from .panel_layer_strip import STRIP, _project
from .probe_lag_cover import request


def spectrum(denominator, outer, axial, transverse):
    """Signed steady amplitudes for equal source and sensor layer thicknesses."""
    if not 0 <= outer <= 1 or denominator < 1 or min(axial, transverse) < 1:
        raise ValueError("check outer weight, layer and mode counts")
    depth = 1/denominator
    lo, hi = STRIP
    m = np.arange(axial)+.5
    y = np.pi*np.arange(1., transverse+1, 2.)[:, None]
    lam = y**2+(np.pi*m)**2
    flux = -4*2e6*.01*(np.sin(hi*y)-np.sin(lo*y))/((hi-lo)*y**3)
    source = np.sinc(depth*m)
    sensor = 2*(1-outer)*source+(2*outer-1)*np.sinc(depth*m/2)
    coeff = flux*(2*.01/10)*source*sensor/lam
    def tail(scale):
        return _project(depth, scale*depth, axial, transverse, lambda z: 0*z)["radius_K"]
    radius = 2*(1-outer)*tail(1.)+abs(2*outer-1)*tail(.5)
    return .1*lam, coeff, radius


def exposure(rate, tau):
    """Contributions of turn-on and delayed turn-off to [90,110] ms."""
    on = _window_weights(rate, tau, .09, .02)[2]
    off = .5*_window_weights(rate, tau, 0., .01)[2]
    return on, off


def transfer(cover, denominator=64, outer=.75, axial=512, transverse=64):
    rate, coeff, tail = spectrum(denominator, outer, axial, transverse)
    cache = {}

    def path(tau):
        if tau not in cache:
            on, off = exposure(rate, tau)
            # Integrate each sign separately before taking endpoint differences.
            cache[tau] = [float(np.sum(np.maximum(coeff, 0)*on-np.minimum(coeff, 0)*off)),
                          float(np.sum(np.minimum(coeff, 0)*on-np.maximum(coeff, 0)*off))]
        return cache[tau]

    def band(box):
        lo, hi = -tail, tail
        for (a, b), tau, w in zip(box, (.0025, .0045), (.75, .25)):
            # Each step decreases with lag. The pulse need not.
            plus_a, minus_a = path(np.nextafter(a*tau, 0.))
            plus_b, minus_b = path(np.nextafter(b*tau, np.inf))
            lo += w*(plus_b+minus_a)
            hi += w*(plus_a+minus_b)
        return [lo, hi]

    rows = [dict(row, rise_K=band(row["lag_scales"])) for row in cover["leaves"]
            if row["state"] != "excluded"]
    def hull(group):
        if group:
            return [min(r["rise_K"][0] for r in group), max(r["rise_K"][1] for r in group)]
    return dict(depth_m=.01/denominator, outer_weight=outer, series_tail_K=tail,
                all_retained_K=hull(rows), feasible_boxes_K=hull([r for r in rows if r["state"] == "feasible"]),
                nominal_K=band([[1., 1.]]*2), retained=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels", type=int, default=6)
    parser.add_argument("--denominator", type=int, default=64)
    parser.add_argument("--outer", type=float, default=.75)
    parser.add_argument("--axial", type=int, default=512)
    parser.add_argument("--transverse", type=int, default=64)
    args = vars(parser.parse_args())
    result = transfer(solve(request(args.pop("levels"))), **args)
    print(json.dumps(result, allow_nan=False))
