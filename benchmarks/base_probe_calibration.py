"""Synthetic local log on a patch with unknown common response."""
import argparse
import json

import numpy as np

from .base_probes import request


def calibrated():
    data = request()
    p = data["relative_probes"]["side"]
    del p["point_m"]
    p["patch_m"] = [[0., 0., .1], [.2, 0., .1], [0., 0., .5]]
    p["response_uv"] = dict(u=[0., .25, 1.], v=[0., 1.], values=[[1., 1.]]*3,
                            lower=[[0., 0.]]*3, upper=[[2., 3.]]*3)
    p["readout"] = dict(tau_s=.0001, initial_m=.1e-6)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int)
    parser.add_argument("--delay-cells", type=int)
    parser.add_argument("--slide-uv", type=float, nargs=2)
    parser.add_argument("--fixed-profile", action="store_true")
    gate = parser.add_mutually_exclusive_group()
    gate.add_argument("--third", action="store_true")
    gate.add_argument("--forecast-um", type=float)
    args = parser.parse_args()
    data = calibrated()
    probe = data["relative_probes"]["side"]
    if args.slide_uv is not None:
        probe["slide_uv"] = args.slide_uv
    if args.fixed_profile:
        table = probe["response_uv"]
        table["lower"] = table["upper"] = table["values"]
    if args.forecast_um is not None:
        probe["forecast"] = dict(windows_s=[[.03, .04]], tolerance_m=args.forecast_um*1.e-6)
    if args.third:
        probe["windows_s"].append([.03, .04])
    if args.delay_cells is not None:
        probe["delay_knots_s"] = np.linspace(-.001, .001, args.delay_cells+1).tolist()
    if args.count is not None:
        data["count"] = args.count
        data["relative_probes"]["side"]["tail_correction"] = True
    data["relative_probes"]["side"]["fit_response"] = True
    print(json.dumps(data, allow_nan=False))
