"""Carry shared lag calibration into a synthetic thin-layer heat pulse."""
import argparse
import json
import math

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
    inversions = set()
    absolute = float(np.sum(abs(coeff)))

    def path(tau):
        if tau not in cache:
            on, off = exposure(rate, tau)
            # Integrate each sign separately before taking endpoint differences.
            cache[tau] = [float(np.sum(np.maximum(coeff, 0)*on-np.minimum(coeff, 0)*off)),
                          float(np.sum(np.minimum(coeff, 0)*on-np.maximum(coeff, 0)*off))]
        return cache[tau]

    def band(box, *, joint=False):
        lo, hi = -tail, tail
        for (a, b), tau, w in zip(box, (.0025, .0045), (.75, .25)):
            # Each step decreases with lag. The pulse need not.
            left, right = np.nextafter(a*tau, 0.), np.nextafter(b*tau, np.inf)
            plus_a, minus_a = path(left)
            plus_b, minus_b = path(right)
            if plus_b > plus_a or minus_b < minus_a:
                inversions.add((float(left), float(right)))
            low = min(plus_b, plus_a)+min(minus_a, minus_b)
            high = max(plus_a, plus_b)+max(minus_a, minus_b)
            if joint:
                # For x=log(tau), the kernel second derivative integrates to zero
                # and has L1 norm <= E[Z^2+3Z+1]=6 for exponential Z.
                # Each unfiltered modal pulse stays in [0,1], so |f''|<=3.
                radius = 3*absolute*math.log1p((right-left)/left)**2/8
                ends = plus_a+minus_a, plus_b+minus_b
                low = max(low, min(ends)-radius)
                high = min(high, max(ends)+radius)
                if low > high:
                    raise ArithmeticError("inconsistent lag bounds")
            lo += w*low
            hi += w*high
        return [lo, hi]

    rows = [dict(row, rise_K=band(row["lag_scales"]),
                 joint_K=band(row["lag_scales"], joint=True))
            for row in cover["leaves"] if row["state"] != "excluded"]
    def hull(group, key="rise_K"):
        if group:
            return [min(r[key][0] for r in group), max(r[key][1] for r in group)]
    verified = [r for r in rows if r["state"] == "feasible"]
    nominal = band([[1., 1.]]*2)
    return dict(depth_m=.01/denominator, outer_weight=outer, series_tail_K=tail,
                all_retained_K=hull(rows), feasible_boxes_K=hull(verified),
                joint_retained_K=hull(rows, "joint_K"), joint_feasible_K=hull(verified, "joint_K"),
                nominal_K=nominal, endpoint_order_reversals=sorted(inversions), retained=rows)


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
