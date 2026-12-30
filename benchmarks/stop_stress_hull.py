"""One continuum guide offset range over a convex family of synthetic inputs."""
import argparse
from itertools import product
import json

import numpy as np

from benchmarks.stop_ritz import E, K, L, W
from os_physics import stop_guide


def _switch(d, beta):
    return stop_guide._switch(d, beta, W)


def study(vertices, degree=5, pixels=48, panels=48):
    """Rows are load (N), guide skew (nm), gap change (nm)."""
    vertices = np.asarray(vertices, float)
    inputs = [dict(load_N=float(f), skew_m=float(s*1e-9), gap_change_m=float(g*1e-9))
              for f, s, g in vertices]
    data = stop_guide.solve(L, W, E, K, [3, 4, 0], 1.5e-9, 24.e-9, [-4.375, 5.625], .5, inputs,
                            degree=degree, pixels=pixels, panels=panels)
    return dict(data, vertices=vertices.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, default=5)
    parser.add_argument("--pixels", type=int, default=48)
    parser.add_argument("--panels", type=int, default=48)
    parser.add_argument("--load-N", type=float, nargs=2, default=[.48, .52])
    parser.add_argument("--skew-nm", type=float, nargs=2, default=[-.27, -.23])
    parser.add_argument("--gap-nm", type=float, nargs=2, default=[-.02, .02])
    parser.add_argument("--paired", action="store_true")
    args = parser.parse_args()
    family = zip if args.paired else product
    corners = list(dict.fromkeys(family(args.load_N, args.skew_nm, args.gap_nm)))
    print(json.dumps(study(corners, args.degree, args.pixels, args.panels), allow_nan=False))
