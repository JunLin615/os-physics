"""Test a single clamp trace across different axial grids."""
from fractions import Fraction as Q
import json

import numpy as np

from os_physics.monitor_bracket import _round
from .layer_centers import moment_rows
from .layer_paired_work import fields, loads
from .layer_width import extreme


def system(x, faces, direct, work):
    height = Q(.01)-Q(.0075)
    vertices = np.array([[Q(float(y))/Q(.0025), (Q(.01)-Q(float(z)))/height]
                         for y, z in x[:, 1:]], object)
    rows = moment_rows(list(faces.values()), vertices, (1, 1), radial=True)
    # Node numbers change with x resolution. Map the two ends by their
    # normalized face coordinates, keeping diagonal pairs for vertices.
    keys = {tuple(sorted(tuple(vertices[i]) for i in pair)): pair for pair in rows}
    if len(keys) != len(rows):
        raise ValueError("nonunique physical trace")
    order = sorted(keys)
    pairs = [keys[k] for k in order]
    matrix = np.array([rows[k] for k in pairs]).T
    cost = np.array([direct[k]-work[k] for k in pairs]) * (9/(Q(.0025)*height))
    return order, matrix, cost


def conditional(matrix, target, first, second):
    """Condition a second reading on exact cancellation of the first."""
    m = np.vstack((matrix, first/10**6))
    b = np.append(target, Q())
    lo, x = extreme(m, b, second)
    neg, y = extreme(m, b, -second)
    result = dict(conditional_Pa=[_round(lo, -1), _round(-neg, 1)])
    if lo <= 0 <= -neg:
        witness = x if not lo else (-neg*x-lo*y)/(-neg-lo)
        if (not np.array_equal(m @ witness, b) or second @ witness
                or min(witness) < 0 or max(witness) > 1):
            raise ArithmeticError("invalid common trace")
        result["coefficients"] = list(map(str, witness))
    return result


def compare(first, second):
    order, matrix, a = first
    keys, check, b = second
    if order != keys or not np.array_equal(matrix, check):
        raise ValueError("inconsistent trace coordinates or moments")
    return conditional(matrix, np.array([Q(1, 9), Q(1, 36), Q(1, 36), Q(1, 45)]), a, b)


def build(level):
    x, faces, solid = fields(6, 8, clamp_splits=level)
    return system(x, faces, *loads(x, faces, solid))


if __name__ == "__main__":
    print(json.dumps(compare(build(1), build(2)), allow_nan=False))
