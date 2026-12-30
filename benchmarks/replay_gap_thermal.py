"""Exact attribution of lost thermal uniformity on the synthetic free coupon."""
from fractions import Fraction as Q
import json
from unittest.mock import patch

import numpy as np

from benchmarks.replay_gap import coupon, solve
from os_physics import _sparse, assembly


def _solve(matrix, loads):
    """Rational elimination for the small positive definite thermal block."""
    n = len(matrix)
    rows = [a+list(b) for a, b in zip(matrix, zip(*loads))]
    for i in range(n):
        pivot = rows[i][i]
        if pivot <= 0:
            raise ValueError("expected a positive definite block")
        rows[i] = [x/pivot for x in rows[i]]
        for j in range(n):
            scale = rows[j][i]
            if i != j and scale:
                rows[j] = [a-scale*b for a, b in zip(rows[j], rows[i])]
    return list(zip(*(r[n:] for r in rows)))


def audit():
    model = coupon()
    del model["anchors"]["right"]["stop"]
    matrix, boundary, factor = _sparse.matrix, assembly._boundary, _sparse.factor
    blocks, masks, solves = [], [], []

    def assemble(ids, local, size):
        out = matrix(ids, local, size)
        if np.shape(ids)[1] == 4:
            blocks.append((ids, local, out))
        return out

    def constrain(n, fixed):
        t, free = boundary(n, fixed)
        masks.append(free)
        return t, free

    def capture(a, hint):
        direct = factor(a, hint)
        if not hint.startswith("provide a thermal reference"):
            return direct

        def record(rhs):
            t = direct(rhs)
            solves.append((a, rhs, t))
            return t
        return record

    with patch.object(_sparse, "matrix", assemble), patch.object(assembly, "_boundary", constrain), \
            patch.object(_sparse, "factor", capture):
        solve(model)
    (cells, local, h), = blocks
    (a, rhs, t), = solves
    free, = masks
    ids = np.flatnonzero(free)
    if (h[free][:, free] != a).nnz:
        raise ValueError("expected conduction only")
    block = [[Q(float(x)) for x in row] for row in a.toarray()]
    z = [Q(0)]*len(free)
    for nodes, element in zip(cells, local):
        for i, row in zip(nodes, element):
            z[i] -= 310*sum(Q(float(x)) for x in row)
    element = [z[i] for i in ids]
    assembled = [-310*sum(Q(float(x)) for x in row) for row in h[free].toarray()]
    reduced = [Q(float(b))-310*sum(row) for b, row in zip(rhs, block)]
    observed = [Q(float(x))-310 for x in t]
    actual = [sum(a*x for a, x in zip(row, observed)) for row in block]
    stages = [[Q(0)]*len(ids), element, assembled, reduced, actual]
    loads = [[x-y for x, y in zip(after, before)]
             for before, after in zip(stages, stages[1:])]
    shifts = _solve(block, loads)
    if tuple(map(sum, zip(*shifts))) != tuple(observed):
        raise ArithmeticError("attribution does not close")
    # Equal-volume tetrahedra in this coupon. Testing axial equilibrium
    # with u_x=x and nu=0 gives mean end motion from mean temperature.
    weights = np.bincount(cells.ravel())[ids]
    result = {}
    for label, shift in zip(("element", "assembly", "boundary", "solve", "total"),
                            shifts+[observed]):
        mean = sum(int(w)*d for w, d in zip(weights, shift))/cells.size
        result[label] = dict(mean_K=float(mean),
                             mean_normal_m=float(Q(3, 5)*Q(.02)*Q(2.e-5)*mean),
                             free_error_K=list(map(float, shift)))
    return dict(free_nodes=ids.tolist(), contributions=result)


if __name__ == "__main__":
    print(json.dumps(audit(), allow_nan=False))
