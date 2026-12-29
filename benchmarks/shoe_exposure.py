"""Finite synthetic stop window read directly from a parts history."""
import argparse
import json

import numpy as np

from os_physics import solve
from .cut_shoe import case


def request(steps=1, seed=0.):
    d = case(2, 2*steps, seed)
    d["anchors"]["shoe"]["stop"]["gap_m"] = 5.04e-6
    d["thermal"]["stop_feedback"]["bath_K"] = np.repeat([290.,320.], steps).tolist()
    d["thermal"].pop("snapshot_indices")
    d["thermal"]["stop_windows"] = dict(center=dict(frame="bench",
        nodes_m=[[.02,y,z] for y in (.0048,.005) for z in (.0032,.0042)],
        triangles=[[0,1,3],[0,3,2]], window_s=[.25,.75], tolerance_m=1e-10))
    return d


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--emit", action="store_true")
    mode.add_argument("--restart", action="store_true")
    args = parser.parse_args()
    if args.restart:
        print(json.dumps(dict(model=solve(request())["case"], initial_Pa=[0.,1e6],
                              restart=dict(depth=2, spread_K=1e-6, spread_N=1e-4),
                              halvings=1, limits=dict(mean_duration_s=.001))))
    elif args.emit:
        print(json.dumps(request()))
    else:
        for n in (1,4,16):
            for seed in (0.,1e6):
                try:
                    print(n, seed, solve(request(n, seed))["fields"]["stop_windows"], flush=True)
                except (RuntimeError, ValueError) as exc:
                    print(n, seed, "unresolved", exc, flush=True)
