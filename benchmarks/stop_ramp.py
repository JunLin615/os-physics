"""Separate heat discretization from active-set error using an axial ramp solution."""
import argparse
import json

import numpy as np

from benchmarks.stop_gradient import study, replay
from benchmarks.stop_footprint import geometry


def slab(x, times, modes, backward=False):
    """Equal 1 K/s end ramps. Separate the stationary parabolic lag."""
    if type(modes) is not int or modes < 1:
        raise ValueError("positive odd mode count required")
    length, diffusivity = .02, 1.e-5
    wave = np.pi*np.arange(1, 2*modes, 2)
    rates = diffusivity*(wave/length)**2
    if backward:
        exponents = np.cumsum(np.log1p(np.diff(times)[:, None]*rates), axis=0)
    else:
        exponents = times[1:, None]*rates
    decay = np.exp(-exponents)
    transient = (decay*(4*length**2/diffusivity/wave**3)) @ np.sin(wave[:, None]*x/length)
    result = np.zeros((len(times), len(x)))
    result[1:] = times[1:, None]-x*(length-x)/(2*diffusivity)+transient
    result[:, (x == 0) | (x == length)] = times[:, None]
    return result


def compare(axial=2, steps=8, gap_m=440e-9, modes=128, tolerance_s=1e-6):
    s = geometry(1, 1, 0, axial)
    s["stops"][0]["gap_m"] = gap_m
    x = np.asarray(s["nodes_m"])[:, 0]
    times = np.linspace(0., 10., steps+1)
    rows = dict(fem=study(axial, steps, gap_m, tolerance_s))
    for name, be in (("backward", True), ("continuous", False)):
        temperatures = slab(x, times, modes, be)
        row = replay(s, times, temperatures, tolerance_s)
        row["mode_change_K"] = float(abs(slab(x, times, 2*modes, be)-temperatures).max())
        rows[name] = row
    return dict(axial=axial, steps=steps, modes=modes, gap_m=gap_m,
                cases={k: {key: value for key, value in r.items() if key != "intervals"}
                       for k, r in rows.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--axial", type=int, default=2)
    parser.add_argument("--steps", nargs="+", type=int, default=[4, 8, 16])
    parser.add_argument("--gap-nm", type=float, default=440.)
    args = parser.parse_args()
    for steps in args.steps:
        print(json.dumps(compare(args.axial, steps, args.gap_nm*1e-9), allow_nan=False))
