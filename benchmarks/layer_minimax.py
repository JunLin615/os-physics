"""Minimum common direct/work tolerance under axial mesh changes."""
from fractions import Fraction as Q
import json
import numpy as np

from os_physics.monitor_bracket import _round
from .layer_width import extreme
from .layer_shared_axial import build


def minimax(matrix, target, costs):
    """Certify the smallest maximum absolute reading with box slacks."""
    costs = np.array(costs, dtype=object)
    scale = max(Q(1), *(sum(abs(row)) for row in costs))
    k, n = costs.shape
    m = len(target)
    # e = tolerance / scale. Both e and (e +/- c.x/scale)/2
    # belong to [0,1] at any optimum by the triangle inequality.
    rows = np.full((m+2*k, n+1+2*k), Q())
    rows[:m, :n] = matrix
    rows[m:, :n] = np.vstack((costs, -costs))/scale
    rows[m:, n] = Q(-1)
    np.fill_diagonal(rows[m:, n+1:], Q(2))
    rhs = np.append(target, np.full(2*k, Q()))
    objective = np.full(n+1+2*k, Q())
    objective[n] = Q(1)
    price, solution = extreme(rows, rhs, objective)
    delta = costs @ solution[:n]
    if max(abs(delta)) != scale*price:
        raise ArithmeticError("slack optimum does not match witness")
    return scale*price, delta, solution[:n]


def study(systems):
    keys, matrix, _ = systems[0]
    if any(order != keys or not np.array_equal(matrix, data) for order, data, _ in systems):
        raise ValueError("inconsistent physical aperture")
    target = np.array([Q(1, 9), Q(1, 36), Q(1, 36), Q(1, 45)])
    value, delta, coeff = minimax(matrix, target, [row[2] for row in systems])
    return dict(tolerance_Pa=[_round(value, s) for s in (-1, 1)],
                difference_Pa=[float(d) for d in delta],
                coefficients=list(map(str, coeff)))


if __name__ == "__main__":
    grids = [build(1), build(2), build(3)]
    for count in (2, 3):
        print(json.dumps(dict(levels=count, **study(grids[:count])), allow_nan=False))
