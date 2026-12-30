"""Cross refinement at fixed physical strip depth with a two-zone sensitivity."""
import argparse
import json

import numpy as np

from benchmarks.panel_layer_strip import TIMES, layer, model
from os_physics import solve


def compare(nx, ny, denominator, modes, outer=.75):
    """Uniform source over L/denominator. Outer half receives weight outer."""
    if denominator < 1 or nx % denominator or not .5 <= outer <= 1:
        raise ValueError("align the source layer and use outer weight in [.5,1]")
    data = model(nx, ny, modes, nx//denominator)
    probes = data["grid_probes"]
    depth = 1/denominator
    probes["half"] = dict(probes["strip"], low_m=[.01*(1-depth/2), .0055, 0.])
    rows = solve(data)["grid_probes"]
    # A convex mixture of whole and half boxes avoids subtracting nearby means.
    weights = np.array([2*(1-outer), 2*outer-1])
    def readings(key, series=True):
        return weights @ np.array([(row["series"] if series else row)[key][1:]
                                   for row in (rows["strip"], rows["half"])])
    stair = readings("history_rise_K")
    grid = readings("history_K", False)-300
    reference = [[layer(t, depth, d, axial=4096, transverse=256)
                  for t in TIMES] for d in (depth, depth/2)]
    def smooth(key):
        return weights @ np.array([[sample[key] for sample in row] for row in reference])
    exact = smooth("rise_K")
    return dict(nx=nx, ny=ny, modes=modes, depth_m=.01*depth, outer=outer, times_s=TIMES,
                smooth_K=exact.tolist(), staircase_K=stair.tolist(), grid_K=grid.tolist(),
                smooth_radius_uK=(1e6*smooth("radius_K")).tolist(),
                staircase_radius_uK=(1e6*readings("history_radius_K")).tolist(),
                load_uK=(1e6*(stair-exact)).tolist(), grid_minus_staircase_uK=(1e6*(grid-stair)).tolist(),
                total_uK=(1e6*(grid-exact)).tolist())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nx", type=int, nargs="+", default=[64, 128])
    p.add_argument("--ny", type=int, nargs="+", default=[20, 40])
    p.add_argument("--denominator", type=int, default=64)
    p.add_argument("--modes", type=int, default=512)
    p.add_argument("--outer", type=float, default=.75)
    a = p.parse_args()
    for x in a.nx:
        for y in a.ny:
            print(json.dumps(compare(x, y, a.denominator, a.modes, a.outer), allow_nan=False), flush=True)
