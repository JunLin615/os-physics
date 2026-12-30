"""Exact second moment ranges at fixed area, centroid and zero leakage."""
from fractions import Fraction as Q
from itertools import combinations
import json

import numpy as np
from scipy.optimize import linprog

from os_physics import mesh
from .layer_centers import moment_rows, feasible


def solve_basis(matrix, rhs):
    rows = [list(row)+[b] for row, b in zip(matrix, rhs)]
    n = len(rows)
    for i in range(n):
        pivot = next((j for j in range(i, n) if rows[j][i]), None)
        if pivot is None:
            return None
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [v/rows[i][i] for v in rows[i]]
        for j in range(n):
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
    # A nearly tied cost can select the wrong box face. Try dual
    # vertices in order of proposed slack, reconstructing the face
    # from exact reduced costs instead of trusting the floating basis.
    slack = abs(cost.astype(float)-trial.eqlin.marginals @ matrix.astype(float))
    for indices in combinations(np.argsort(slack), len(target)):
        ids = list(indices)
        block = matrix[:, ids]
        price = solve_basis(block.T, cost[ids])
        if price is None:
            continue
        reduced = cost-price @ matrix
        x = np.array([Q(int(r < 0)) if r else v for r, v in zip(reduced, fixed)])
        x[ids] = Q()
        x[ids] = solve_basis(block, target-matrix @ x)
        if min(x) < 0 or max(x) > 1:
            continue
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
