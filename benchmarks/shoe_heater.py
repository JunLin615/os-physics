"""Drive the cold shoe with a uniform, positive surface heater before switching baths."""
import argparse
import json

import numpy as np

from .shoe_face_rates import integrate
from .shoe_folds import geometry
from .shoe_tolerance import hot_time
from .shoe_tree import FAILURES


def load(divisions, power_W):
    """Constant flux on the 10 mm square at x=20 mm, including open areas."""
    if not 0 <= power_W < np.inf:
        raise ValueError("finite nonnegative heater power required")
    mesh = geometry(divisions)
    xyz = np.asarray(mesh["nodes_m"])
    load_W = np.zeros(len(xyz))
    for tet in mesh["tetrahedra"]:
        face = [i for i in tet if xyz[i, 0] == .02]
        if len(face) == 3:
            a, b, c = xyz[face]
            area = np.linalg.norm(np.cross(b-a, c-a))/2
            load_W[face] += area/1e-4*power_W/3
    return load_W


def compare(divisions=1, power_W=2.5, duration_s=5., fraction=.5,
            holds_s=(.00096, .00125), warms_K=(320., 325.), method="DOP853", rtol=1e-9):
    """Turn off the film before a cold, warm and cold sequence."""
    if method not in ("DOP853", "Radau"):
        raise ValueError("unsupported dense output")
    source = load(divisions, power_W)
    result = dict(heater_W=source.tolist(), pulses=[])
    settings = dict(method=method, divisions=divisions, consistent_fraction=fraction)
    try:
        prep = integrate(np.full(len(source), 300.), rtol, heater_W=source,
                         baths_K=(320.,), hold_s=duration_s, **settings)[0]
    except FAILURES as exc:
        result["unresolved"] = str(exc)
        return result
    result.update(preparation=prep, heater_J=float(source.sum()*duration_s))
    for duration in holds_s:
        for warm in warms_K:
            dense, rows = [], []
            trial = dict(hold_s=duration, warm_K=warm, holds=rows)
            result["pulses"].append(trial)
            try:
                integrate(prep["end_K"], rtol, baths_K=(290., warm, 290.),
                          hold_s=duration, max_step_s=duration/8, observe=dense.append,
                          completed=rows.append, **settings)
            except FAILURES as exc:
                trial["unresolved"] = str(exc)
            for h, sol in zip(rows, dense):
                try:
                    h["hot"] = hot_time(sol, 7 if method == "DOP853" else 3, 20)
                except FAILURES as exc:
                    h["hot_unresolved"] = str(exc)
            excess = [max(h["end_K"])-320 for h in [prep, *rows]]
            trial.update(peak_excess_K=excess, reentry="unresolved")
            if len(rows) >= 2:
                if excess[0] > 1e-7 and excess[1] < -1e-7 and excess[2] > 1e-7:
                    trial["reentry"] = "witness_at_edges"
                elif rows[1].get("hot", {}).get("duration_s", [None, None])[1] == 0:
                    trial["reentry"] = "no_hot_time_on_warm_interpolant"
                elif excess[1] > 1e-7:
                    trial["reentry"] = "hot_at_warm_entry"
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--divisions", type=int, default=1)
    p.add_argument("--duration-s", type=float, default=5.)
    p.add_argument("--power-W", type=float, default=2.5)
    p.add_argument("--holds-s", nargs="+", type=float, default=[.00096, .00125])
    p.add_argument("--warms-K", nargs="+", type=float, default=[320., 325.])
    p.add_argument("--fraction", type=float, default=.5)
    p.add_argument("--method", choices=["DOP853", "Radau"], default="DOP853")
    p.add_argument("--rtol", type=float, default=1e-9)
    args = p.parse_args()
    print(json.dumps(dict(settings=vars(args), **compare(**vars(args))), allow_nan=False))
