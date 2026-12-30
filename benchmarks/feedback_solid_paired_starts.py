"""Stratified independent active-node starts and their moving-prism reflections."""
import argparse
import json

import numpy as np

from .feedback_solid_branches import setup
from .feedback_solid_dual_clip import paired, search, symmetric_prism


def starts(size, nodes, swap, count, low, high, seed):
    if type(count) is not int or count < 1 or not 0 <= low < high <= 60:
        raise ValueError("positive pair count and rise interval within [0,60] K required")
    rng = np.random.default_rng(seed)
    draws = np.column_stack([rng.permutation(count)+rng.random(count) for _ in nodes])
    for rise in low+(high-low)*draws/count:
        initial = np.full(size, 300.)
        initial[nodes] += rise
        yield initial
        yield initial[swap]


def study(n=8, depth=4, order=3, watts=2.8, count=4, low=3., high=23., seed=41):
    case = symmetric_prism(n, depth)
    _, _, _, _, _, active, _, _, _, free = setup(n, depth, order, case=case)
    nodes = free[active]
    x = np.asarray(case["structure"]["nodes_m"])
    lookup = {tuple(pt): i for i, pt in enumerate(x)}
    swap = np.array([lookup[y, a, z] for a, y, z in x])
    if not np.array_equal(np.sort(swap[nodes]), nodes):
        raise ValueError("asymmetric active support")
    seeds = list(starts(len(x), nodes, swap, count, low, high, seed))
    result = search(n, depth, order, watts, (), nodal_seeds=seeds, case=case, lighting=paired(case))
    result.update(seed=seed, pairs=count, interval_K=[low, high])
    states, trials = result["candidates"], result["trials"]
    for row, initial in zip(trials, seeds, strict=True):
        row.pop("extension_error_K", None)
        row["initial_active_K"] = initial[nodes].tolist()
    for state in states:
        T = np.asarray(state["temperature_K"])
        state["reflection_gap_K"] = float(abs(T-T[swap]).max())
        state["partners"] = [i for i, other in enumerate(states)
                             if abs(T[swap]-other["temperature_K"]).max() <= result["separation_K"]]
    for a, b in zip(trials[::2], trials[1::2], strict=True):
        if "candidate" in a and "candidate" in b:
            T = np.asarray(states[a["candidate"]]["temperature_K"])
            a["paired_gap_K"] = float(abs(T[swap]-states[b["candidate"]]["temperature_K"]).max())
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name, default in (("n", 8), ("depth", 4), ("order", 3), ("count", 4), ("seed", 41),
                          ("watts", 2.8), ("low", 3.), ("high", 23.)):
        p.add_argument("--"+name, type=type(default), default=default)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
