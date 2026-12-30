"""Carry verified fast/slow pulse thermometer witnesses through independent grid refinements."""
import argparse
import json

import numpy as np

from benchmarks.panel_layer_null import spectrum
from benchmarks.panel_layer_pulse import pulse
from benchmarks.probe_depth_witness import study
from benchmarks.probe_lag_transfer import exposure


def compare(witness, nx, ny, denominator):
    if "unresolved" in witness:
        return dict(unresolved=witness["unresolved"])
    if .01/denominator != witness["depth_m"]:
        raise ValueError("keep the same layer depth as the calibration transfer")
    rate, zones = spectrum(nx, ny, denominator)
    outer = witness["outer_weight"]
    modes = (1-outer)*zones[0]+outer*zones[1]
    trials = []
    for point in witness["trials"]:
        paths = []
        for key in ("fast_s", "slow_s"):
            on, off = exposure(rate, point[key])
            paths.append(float((modes*(on-off)).sum()))
        value = .75*paths[0]+.25*paths[1]
        sign = int(np.sign(value-witness["limit_K"]))
        trials.append(dict(slow_scale=point["slow_scale"], fast_K=paths[0], slow_K=paths[1],
                           rise_K=value, sign=sign, smooth_sign=point["sign"],
                           reverses=bool(sign*point["sign"] < 0),
                           difference_K=value-point["rise_K"], smooth_radius_K=point["radius_K"]))
    return dict(nx=nx, ny=ny, trials=trials)


def emit(nx, ny, denominator, point):
    """Return four uncombined measurements. All start at bath temperature."""
    data = pulse(nx, ny, denominator, 1)
    strip, half = (data["grid_probes"][k] for k in ("strip", "half"))
    inner = dict(strip, high_m=[half["low_m"][0], .0095, .01])
    data["grid_probes"] = {speed+"_"+name: dict(box, lag_s=point[speed+"_s"], initial_indicated_K=300.)
                           for speed in ("fast", "slow") for name, box in (("inner", inner), ("outer", half))}
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nx", type=int, nargs="+", default=[128, 256, 512])
    p.add_argument("--ny", type=int, nargs="+", default=[20, 40])
    p.add_argument("--denominator", type=int, default=64)
    p.add_argument("--outer", type=float, default=.75)
    p.add_argument("--limit", type=float, default=.4772665)
    p.add_argument("--levels", type=int, default=6)
    p.add_argument("--emit", type=int, choices=[0, 1])
    a = p.parse_args()
    witness = study(a.limit, a.outer, a.denominator, levels=a.levels)
    if "unresolved" in witness:
        result = witness
    elif a.emit is not None:
        if len(a.nx) != 1 or len(a.ny) != 1 or a.emit >= len(witness["trials"]):
            p.error("select one grid and an available witness")
        result = emit(a.nx[0], a.ny[0], a.denominator, witness["trials"][a.emit])
    else:
        result = dict(witness=witness, grids=[compare(witness, x, y, a.denominator)
                                               for x in a.nx for y in a.ny])
    print(json.dumps(result, allow_nan=False))
