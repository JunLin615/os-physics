"""Exact second moment ranges at fixed area, centroid and zero leakage."""
from fractions import Fraction as Q
from itertools import combinations
import json

import numpy as np
from scipy.optimize import linprog

from os_physics import mesh
from .layer_centers import moment_rows, feasible


def solve3(matrix, rhs):
    rows = [list(row)+[b] for row, b in zip(matrix, rhs)]
    for i in range(3):
        pivot = next((j for j in range(i, 3) if rows[j][i]), None)
        if pivot is None:
            return None
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [v/rows[i][i] for v in rows[i]]
        for j in range(3):
            if j != i:
                rows[j] = [v-rows[j][i]*w for v, w in zip(rows[j], rows[i])]
    return np.array([row[-1] for row in rows])


def extreme(matrix, target, cost):
    """Use floating point only to propose a box face; verify exact KKT."""
    trial = linprog(cost.astype(float), A_eq=matrix.astype(float),
                    b_eq=target.astype(float), bounds=(0, 1))
    if not trial.success:
        raise ArithmeticError("no trial for width")
    fixed = np.array([Q(int(x > .5)) for x in trial.x])
    interior = set(np.flatnonzero((trial.x > 1e-8) & (trial.x < 1-1e-8)))
    for indices in combinations(range(len(cost)), 3):
        if not interior.issubset(indices):
            continue
        ids = list(indices)
        block = matrix[:, ids]
        price = solve3(block.T, cost[ids])
        if price is None:
            continue
        x = fixed.copy()
        x[ids] = Q()
        x[ids] = solve3(block, target-matrix @ x)
        if min(x) < 0 or max(x) > 1:
            continue
        reduced = cost-price @ matrix
        lower = price @ target+sum(min(Q(), r) for r in reduced)
        if lower == cost @ x and np.array_equal(matrix @ x, target):
            return lower, x
    raise ArithmeticError("no exact primal-dual width certificate")


def study(t, reflected):
    grid = mesh.solve([1, t, t], [1., float(t), float(t)], "plate")
    nodes = np.array(grid["nodes_m"])[:, 1:]
    if not np.array_equal(nodes, nodes.astype(int)):
        raise ValueError("expected integer grid")
    x = np.abs(nodes.astype(int)-[0, t*int(reflected)]).astype(object)*Q(4, t)
    rows = moment_rows(grid["faces"]["x-"], x, (1, 1), radial=True)
    target = np.array([Q(1, 9), Q(1, 36), Q(1, 36)])
    test = feasible([(w, (a/w, b/w)) for w, a, b, _ in rows.values()], target[0], [Q(1, 4)]*2)
    if not test["feasible"]:
        return test
    data = np.array(list(rows.values())).T
    witnesses, bounds = [], []
    for sign in (1, -1):
        value, coeff = extreme(data[:3], target, sign*data[3])
        bounds.append(sign*value/target[0])
        witnesses.append([[*key, str(v)] for key, v in zip(rows, coeff) if v])
    return dict(feasible=True, radial=bounds, includes_target=bounds[0] <= Q(1, 5) <= bounds[1],
                coefficients=witnesses)


if __name__ == "__main__":
    for t in (4, 8):
        for side in (False, True):
            print(json.dumps(dict(t=t, reflected=side, **study(t, side)), default=str))
