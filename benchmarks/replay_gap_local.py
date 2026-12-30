"""Propagate thermal roundoff to the free stop face before testing contact."""
import inspect
from itertools import combinations
import json
from unittest.mock import patch

import numpy as np

from benchmarks.replay_gap import coupon, solve
from benchmarks.replay_gap_thermal import audit as thermal
from benchmarks.replay_gap_split import split
from os_physics import _sparse, solid
from os_physics.contact_range import contact_range


def audit():
    model = coupon()
    del model["anchors"]["right"]["stop"]
    budget = thermal()
    actual = split()
    assemble = solid._assemble
    inputs = []

    def capture(*args, **kwargs):
        inputs.append(inspect.signature(assemble).bind(*args, **kwargs).arguments)
        return assemble(*args, **kwargs)

    with patch.object(solid, "_assemble", capture):
        result = solve(model)
    args, = inputs
    face = result["anchors"]["right"]
    ids = actual["node_ids"]
    traces = {}
    for name, data in budget["contributions"].items():
        # Apply small increments alone to avoid subtracting two large loads.
        delta = np.zeros(len(args["nodes_m"]))
        delta[budget["free_nodes"]] = data["free_error_K"]
        xyz, k, f, free, _, edges = assemble(**dict(args, delta_K=delta))
        u = np.zeros_like(f)
        u[free] = _sparse.factor(k[free][:, free], "free bar")(f[free])
        traces[name] = .6*u[3*np.asarray(ids)]
    traces["load_rounding"] = (np.array(actual["contributions"]["temperature"]["normal_m"])
                               - traces["total"])
    traces["combined"] = np.array(actual["contributions"]["total"]["normal_m"])
    mids = {tuple(sorted(edge)): len(xyz)+i for i, edge in enumerate(edges)}

    def summarize(displacements):
        values = dict(zip(ids, displacements.tolist()))
        bounds = []
        means = []
        for tri in face["triangles"]:
            edge = [values[mids[p]] for p in combinations(sorted(tri), 2)]
            bounds.append(contact_range([values[i] for i in tri]+edge, 0))
            means.append(sum(edge)/3)
        return dict(min_m=float(min(a for a, b in bounds)), max_m=float(max(b for a, b in bounds)),
                    mean_m=sum(means)/len(means), nodal_m=displacements.tolist())

    return dict(node_ids=ids, reference_excess_m=actual["reference_excess_m"],
                shifts={name: summarize(t) for name, t in traces.items()})


if __name__ == "__main__":
    print(json.dumps(audit(), allow_nan=False))
