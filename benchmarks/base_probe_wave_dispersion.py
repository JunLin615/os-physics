"""Separate phase dispersion and coupling for the used sixth axial pulse."""
import argparse
import json

import numpy as np

from .base_probe_wave import LIMIT, TRAVEL, echoes, filtered
from .base_probe_wave_transfer import SIXTH


def study(n, shift_us=0, close_us=0):
    if type(n) is not int or n < 1:
        raise ValueError("positive line cell count required")
    if type(shift_us) is not int or type(close_us) is not int:
        raise ValueError("use integer microsecond offsets")
    edges = list(SIXTH.edges_ms)
    for i in (6, 7):
        edges[i] += shift_us/1000
    edges[7] += close_us/1000
    if min(np.diff(edges)) <= 0:
        raise ValueError("gate shifts must keep ordered edges")
    pulse = SIXTH._replace(edges_ms=tuple(edges))
    j = np.arange(n)
    angle = np.pi*(j+.5)
    theta = angle/n
    sign = (-1.)**j
    d = (2+np.cos(theta))/3
    discrete_w = (2*n/TRAVEL)*np.sin(theta/2)/np.sqrt(d)
    discrete_c = -sign/(n*d*np.tan(theta/2))
    continuum_c = -2*sign/angle
    exact = echoes(pulse)
    truncated = filtered(angle/TRAVEL, continuum_c, pulse)
    shifted = filtered(discrete_w, continuum_c, pulse)
    full = filtered(discrete_w, discrete_c, pulse)
    delta = full-exact
    return dict(n=n, shift_us=shift_us, close_us=close_us,
                retained_minus_exact_m=(truncated-exact).tolist(),
                frequency_m=(shifted-truncated).tolist(), coupling_m=(full-shifted).tolist(),
                total_m=delta.tolist(), within=(abs(delta) <= LIMIT).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", nargs="+", type=int, default=[12, 24, 48, 96, 192, 384])
    parser.add_argument("--shift-us", nargs="+", type=int, default=[0])
    parser.add_argument("--close-us", type=int, default=0, help="additional shift of closing edge")
    args = parser.parse_args()
    for n in args.n:
        for shift in args.shift_us:
            print(json.dumps(study(n, shift, args.close_us), allow_nan=False))
