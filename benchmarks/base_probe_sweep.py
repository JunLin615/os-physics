"""Traverse a tetrahedral end face using one translated rectangular aperture."""
import argparse
import json

import numpy as np

from .base_probe_mesh import case


def request(n=1, graded=False):
    data = case([2*n, n, n], "")
    probe = data["relative_probes"]["side"]
    del probe["point_m"], probe["truncation_bound"]
    probe.update(patch_m=[[.2, .01, .07], [.2, .03, .07], [.2, .01, .09]],
                 sweep_uv=[3., -3.], windows_s=[[.002, .009], [.009, .03], [.03, .04]])
    if graded:
        probe["response_uv"] = dict(u=[0., 1.], v=[0., 1.], values=[[0., 0.], [0., 4.]])
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=1)
    parser.add_argument("--graded", action="store_true")
    parser.add_argument("--uncertainty", type=float)
    parser.add_argument("--free-density", action="store_true")
    parser.add_argument("--count", type=int)
    parser.add_argument("--delay-cells", type=int)
    parser.add_argument("--delay-motion-bounds", action="store_true")
    args = parser.parse_args()
    data = request(args.n, args.graded)
    probe = data["relative_probes"]["side"]
    if args.uncertainty is not None:
        if not args.graded or not 0 <= args.uncertainty <= 1:
            parser.error("--uncertainty needs --graded and a fraction in [0,1]")
        table = probe["response_uv"]
        table["lower"] = ((1-args.uncertainty)*np.array(table["values"])).tolist()
        table["upper"] = (np.array(table["values"])+4*args.uncertainty).tolist()
    if args.free_density:
        probe["free_density"] = True
    if args.count is not None:
        data["count"] = args.count
        probe["tail_correction"] = True
    if args.delay_motion_bounds:
        if not args.delay_cells:
            parser.error("--delay-motion-bounds requires --delay-cells")
        probe["delay_motion_bounds"] = True
    if args.delay_cells is not None:
        probe["delay_knots_s"] = np.linspace(-50.e-6, 50.e-6, args.delay_cells+1).tolist()
    print(json.dumps(data, allow_nan=False))
