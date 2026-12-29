"""Synthetic pad pulse with a shared preload reference and independent shutter times."""
import argparse
import json

import numpy as np
from scipy.optimize import brentq

from os_physics import solve
from os_physics.monitor import locate
if __package__:
    from .pad_exposure import pulse
else:
    from pad_exposure import pulse


def traces(pad, n, count, offsets):
    model = pulse(pad, n, count)
    history = solve(model)["history"]
    nodes = model["structure"]["nodes_m"]
    times = model["thermal"]["times_s"][1:]

    def channel(x):
        index = locate(nodes, [x,.01,.005], 1e-12)
        z = np.array([row["structure"]["deformed_m"][index][2] for row in history])
        return dict(times_s=times, z_m=(z-z[0]).tolist())

    return dict(kind="shutter", frame=model["structure"]["frame"], baseline_m=.02,
                source=f"synthetic {pad} pad, n={n}, {count} intervals per leg",
                near=channel(.01), far=channel(.03),
                windows_s=[[31,41,31+d,41+d] for d in offsets])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--count", type=int, default=16)
    parser.add_argument("--emit", choices=("inner", "outer"))
    parser.add_argument("--offsets", nargs="+", type=float, default=[-30,-25,-20,-15,-10,-5,0,5,10,20,30,40])
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(traces(args.emit, args.n, args.count, args.offsets)))
    else:
        cases = [traces(p, args.n, args.count, args.offsets) for p in ("inner", "outer")]
        a, b = [solve(c)["exposures"] for c in cases]
        def margin(offset):
            window = [[31,41,31+offset,41+offset]]
            u, v = [solve(dict(c, windows_s=window))["exposures"][0]["reading_rad"]
                    for c in cases]
            return abs(v)-abs(u)

        previous = None
        for offset, left, right in zip(args.offsets, a, b):
            u, v = left["reading_rad"], right["reading_rad"]
            gap = abs(v)-abs(u)
            row = dict(offset_s=offset, inner_rad=u, outer_rad=v, difference_abs_rad=gap)
            if previous is not None and previous[1]*gap < 0:
                row["crossing_s"] = brentq(margin, *sorted([previous[0], offset]))
            previous = offset, gap
            print(json.dumps(row))
