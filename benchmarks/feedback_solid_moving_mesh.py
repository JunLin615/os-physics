"""Restart moving prism equilibria at fixed watts on changed lateral and depth meshes."""
import argparse
import json

import numpy as np

from .feedback_solid import L, prism
from .feedback_solid_grid import front_seed
from .feedback_solid_moving_search import search
from os_physics import transfer


def midpoint(case, state):
    body = case["structure"]
    ids, b, report = transfer._project([[L/2, L/2, 0.]], body["nodes_m"], case["triangles"], 1e-12)
    if report["uncovered_indices"]:
        raise ValueError("uncovered material midpoint")
    T = b[0] @ np.array(state["temperature_K"])[ids[0]]
    u = b[0] @ np.array(state["displacement_m"])[ids[0]]
    return dict(midpoint_K=float(T), midpoint_z_m=float(u[2]))


def restart(source, n, depth, bounded=False):
    old, new = prism(source["n"], source["depth"]), prism(n, depth)
    states = source["candidates"]
    if not states:
        raise ValueError("no moving state to transfer")
    seeds = [front_seed(old, new, s["temperature_K"]) for s in states]
    target = search(n, depth, source["order"], source["incident_W"], (), nodal_seeds=seeds, bounded=bounded)
    target["bounded"] = bounded
    for trial in target["trials"]:
        # Interior nodes in the surface initializer are placeholders.
        trial.pop("extension_error_K", None)
        index = trial["nodal_seed"]
        before = midpoint(old, states[index])
        trial["source"] = before
        if "candidate" in trial:
            state = target["candidates"][trial["candidate"]]
            after = midpoint(new, state)
            trial.update(after)
            trial.update(delta_K=after["midpoint_K"]-before["midpoint_K"],
                         delta_z_m=after["midpoint_z_m"]-before["midpoint_z_m"],
                         delta_absorbed_W=state["absorbed_W"]-states[index]["absorbed_W"])
    return target


def study(n=4, depth=2, order=3, watts=3.4777366, rises=(7., 13., 13.8), fine=6, deep=4, bounded=False):
    source = search(n, depth, order, watts, rises)
    targets = []
    for i, j in ((fine, depth), (n, deep), (fine, deep)):
        try:
            row = restart(source, i, j, bounded)
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            row = dict(n=i, depth=j, bounded=bounded, unresolved=str(exc))
        targets.append(row)
    return dict(source=source, targets=targets)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bounded", action="store_true")
    p.add_argument("--n", type=int, default=4)
    p.add_argument("--depth", type=int, default=2)
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--watts", type=float, default=3.4777366)
    p.add_argument("--rises", type=float, nargs="+", default=[7., 13., 13.8])
    p.add_argument("--fine", type=int, default=6)
    p.add_argument("--deep", type=int, default=4)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
