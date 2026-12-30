"""Split free axial coupon error into temperature, load and stiffness effects."""
import inspect
import json
from fractions import Fraction as Q
from itertools import combinations
from math import ulp
from unittest.mock import patch

import numpy as np

from benchmarks.replay_gap import coupon, solve
from os_physics import _sparse, solid


def split():
    model = coupon()
    del model["anchors"]["right"]["stop"]
    assemble = solid._assemble
    captured = []

    def capture(*args, **kwargs):
        state = assemble(*args, **kwargs)
        uniform = inspect.signature(assemble).bind(*args, **kwargs).arguments
        original = uniform["delta_K"]
        uniform["delta_K"] = [10.]*len(uniform["nodes_m"])
        captured.append((state, assemble(**uniform), original))
        return state

    with patch.object(solid, "_assemble", capture):
        result = solve(model)
    (state, uniform, temperatures), = captured
    xyz, matrix, load, free, _, edges = state
    if (matrix != uniform[1]).nnz or not np.array_equal(free, uniform[3]):
        raise ValueError("changing temperature changed the free operator")
    face = result["anchors"]["right"]
    lookup = {tuple(sorted(pair)): len(xyz)+i for i, pair in enumerate(edges)}
    strain = Q(2.e-5)*10
    # A uniform initial stress integrates to zero on P2 face vertices and
    # to one third of each incident triangle's force on its edge nodes.
    traction = Q(70_000_000_000)*strain
    ideal = [Q(0)]*len(load)
    for triangle in face["triangles"]:
        for pair in combinations(sorted(triangle), 2):
            ideal[3*lookup[pair]] += traction*Q(.01)**2/12
    affine = [Q(float(x))*strain for x in xyz[:, 0]]
    affine.extend((affine[i]+affine[j])/2 for i, j in edges)
    u = [affine[i//3] if i%3 == 0 else Q(0) for i in free]
    base = matrix[free][:, free].tocsr()
    ku = [sum(Q(float(base.data[k]))*u[base.indices[k]]
              for k in range(base.indptr[i], base.indptr[i+1])) for i in range(len(free))]
    actual = [Q(float(x)) for x in load[free]]
    constant = [Q(float(x)) for x in uniform[2][free]]
    exact = [ideal[i] for i in free]
    direct = _sparse.factor(base, "detached coupon")
    ids = list(face["nodes"])+[k for edge, k in lookup.items() if set(edge) <= set(face["nodes"])]
    mapping = {v: i for i, v in enumerate(free)}
    indices = [mapping[3*i] for i in ids]
    gap = 2.4e-6+25*ulp(2.4e-6)
    margin = float(Q(3, 5)*strain*Q(.02)-Q(gap))
    output = {}
    for name, left, right in (("temperature", actual, constant), ("load", constant, exact),
                              ("stiffness", exact, ku), ("total", actual, ku)):
        residual = np.array([float(a-b) for a, b in zip(left, right)])
        projected = .6*direct(residual)[indices]
        output[name] = dict(rhs_inf_N=float(max(abs(residual))), normal_m=projected.tolist())
    return dict(offset=25, node_ids=list(map(int, ids)), reference_excess_m=margin,
                peak_temperature_error_K=float(max(abs(np.asarray(temperatures)-10))),
                contributions=output)


if __name__ == "__main__":
    print(json.dumps(split(), allow_nan=False))
