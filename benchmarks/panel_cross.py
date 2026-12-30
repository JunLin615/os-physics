"""Reflect a finite bead in depth, separating placement from mesh bias."""
import argparse
import json

import numpy as np

from os_physics.project import run
from .panel_bending import direct, influence, virtual_load
from .panel_patch import registered


def compare(n, depth, mirror_depth, check=False):
    """Loaded minus bare mean slopes of u_x versus z on the x=L face."""
    rows = {}
    for name, span in (("low", (0., .5)), ("high", (.5, 1.)), ("center", (.25, .75))):
        out = run(registered(n, depth, span, mirror_depth=mirror_depth), "import_loads")
        if not rows:
            model = virtual_load(out["case"], axis=2)
            weight = influence(model)
        rows[name] = {}
        for mass, series in out["loaded"].items():
            bare = np.array(out["continuous"][mass]["interval_mean_K"])
            dt = np.array(series["interval_mean_K"])[:, :-1]-bare
            row = dict(slope_rad=(dt @ weight).tolist(),
                       switch_K=series["observation"][0]["end_K"]-300)
            if check:
                row["direct_rad"] = [float(direct(model, v, axis=2)) for v in dt]
            rows[name][mass] = row
    for key, sign in (("odd_rad", -1), ("even_rad", 1)):
        rows[key] = {mass: ((np.array(rows["low"][mass]["slope_rad"])
                             +sign*np.array(rows["high"][mass]["slope_rad"]))/2).tolist()
                     for mass in rows["low"]}
    return dict(n=n, depth=depth, mirror_depth=mirror_depth, **rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, nargs="+", default=[2, 4])
    p.add_argument("--depth", type=int, nargs="+", default=[2])
    p.add_argument("--mirror", action="store_true")
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    for n in a.n:
        for d in a.depth:
            print(json.dumps(compare(n, d, a.mirror, a.check), allow_nan=False), flush=True)
