"""Carry ambiguous lag boxes and their fitted clocks to the thin-layer decision."""
import argparse
from fractions import Fraction as F
import json
import math

import numpy as np

from os_physics._grid_probes import _window_weights
from .probe_common_extra import study as calibration
from .probe_depth_witness import pulse_gain
from .probe_lag_transfer import spectrum


def interval(rate, coeff, tail, box, shift, clock):
    start, end = [float(F(t)*clock+shift) for t in (.09, .11)]
    absolute = float(np.sum(abs(coeff)))
    low, high = -tail, tail
    for (a, b), tau, weight in zip(box, (.0025, .0045), (.75, .25), strict=True):
        left, right = np.nextafter(a*tau, 0.), np.nextafter(b*tau, np.inf)
        points = [float(np.sum(coeff*pulse_gain(rate, x, start, end))) for x in (left, right)]
        radius = 3*absolute*math.log1p((right-left)/left)**2/8
        low += weight*(min(points)-radius)
        high += weight*(max(points)+radius)
    return dict(window_s=[start, end], rise_K=[low, high])


def initial_response(window, box):
    """Exposure per kelvin of a matched, transversely uniform first axial mode."""
    start, end = window
    # Plane amplitude at x=L. Average over the same outer-weighted depth.
    spatial = .5*(np.sinc(.5/64)+np.sinc(.5/128))
    rate = np.array([.1*(np.pi/2)**2])
    bounds = np.zeros(2)
    for (a, b), tau, weight in zip(box, (.0025, .0045), (.75, .25), strict=True):
        for i, lag in enumerate((np.nextafter(a*tau, 0.), np.nextafter(b*tau, np.inf))):
            sensor, field, _ = _window_weights(rate, lag, start, end-start)
            bounds[i] += weight*spatial*(sensor+field)[0]
    return sorted(bounds.tolist())


def study(axial=4096, transverse=256, limit=.4772665, initial_K=0., **options):
    if not math.isfinite(initial_K):
        raise ValueError("finite initial amplitude required")
    if not math.isfinite(limit):
        raise ValueError("finite limit required")
    fitted = calibration(**options)
    out = dict(calibration=fitted, limit_K=limit, axial=axial, transverse=transverse)
    if fitted["status"] != "ambiguous":
        return dict(out, unresolved="no shared-reading witness")
    rate, coeff, tail = spectrum(64, .75, axial, transverse)
    rows = []
    for box, witness in zip(fitted["lag_boxes"], fitted["witnesses"], strict=True):
        row = interval(rate, coeff, tail, box, F(witness["shift_s"]), F(witness["rate"]))
        a, b = row["rise_K"]
        if initial_K:
            response = initial_response(row["window_s"], box)
            lo, hi = sorted(initial_K*x for x in response)
            a, b = a+lo, b+hi
            row.update(pulse_only_K=row["rise_K"], initial_response=response,
                       rise_K=[a, b], initial_K=initial_K)
        rows.append(dict(row, sign=1 if a > limit else -1 if b < limit else 0))
    return dict(out, rows=rows, tail_K=tail, opposite={r["sign"] for r in rows} == {-1, 1})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--axial", type=int, default=4096)
    p.add_argument("--transverse", type=int, default=256)
    p.add_argument("--initial-K", type=float, default=0.)
    p.add_argument("--limit", type=float, default=.4772665)
    p.add_argument("--fast-ppm", type=float, default=.01)
    p.add_argument("--slow-ppm", type=float, default=.01)
    p.add_argument("--shift-s", type=float, default=4e-9)
    p.add_argument("--rate-ppm", type=float, default=0.)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
