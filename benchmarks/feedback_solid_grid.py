"""Reseed fixed-geometry prism roots by physical front position on new meshes."""
import argparse
import json

import numpy as np

from os_physics import transfer
from .feedback_solid_branches import attempts, setup


def front_seed(old, new, temperature):
    """Only surface nodes can be active. Do not transfer volumetric heat."""
    x = np.array(new["structure"]["nodes_m"])
    front = new["observe"]
    ids, b, coverage = transfer._project(
        x[front], old["structure"]["nodes_m"], old["triangles"], 1e-12)
    if coverage["uncovered_indices"]:
        raise ValueError("uncovered target front")
    t = np.full(len(x), 300.)
    t[front] += np.sum(b*(np.asarray(temperature)[ids]-300.), axis=1)
    return t


def compare(n=4, depth=2, order=3, watts=4., seeds=(301., 307., 311., 313.),
            fine=6, deep=4, high=4):
    source = setup(n, depth, order)
    roots = list(attempts(source, watts, seeds, fields=True))
    for a, b, k in [(n, depth, order), (fine, depth, order), (n, deep, order),
                    (fine, deep, order), (n, depth, high)]:
        target = source if (a, b, k) == (n, depth, order) else setup(a, b, k)
        for original in roots:
            sample = dict(n=a, depth=b, order=k, source_seed_K=original["seed_K"])
            if target is source or "unresolved" in original:
                state = dict(original)
                if target is not source:
                    yield dict(sample, unresolved="no source root", source_error=state["unresolved"])
                    continue
            else:
                try:
                    seed = front_seed(source[0], target[0], original["temperature_K"])
                    state, = attempts(target, watts, [seed.tolist()])
                except (ValueError, RuntimeError) as exc:
                    yield dict(sample, unresolved=str(exc))
                    continue
            for key in ("seed_K", "temperature_K", "displacement_m"):
                state.pop(key, None)
            if "midpoint_K" in state:
                state["delta_K"] = state["midpoint_K"]-original["midpoint_K"]
                state["delta_z_m"] = state["midpoint_m"][2]-original["midpoint_m"][2]
            yield dict(sample, **state)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=4)
    p.add_argument("--depth", type=int, default=2)
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--watts", type=float, default=4.)
    p.add_argument("--seeds", type=float, nargs="+", default=[301., 307., 311., 313.])
    p.add_argument("--fine", type=int, default=6)
    p.add_argument("--deep", type=int, default=4)
    p.add_argument("--high", type=int, default=4)
    for row in compare(**vars(p.parse_args())):
        print(json.dumps(row, allow_nan=False), flush=True)
