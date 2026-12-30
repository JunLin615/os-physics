"""Work contrasts on the same ideal rod with one shared primal error."""
from fractions import Fraction as Q
from itertools import combinations
import json
import numpy as np

from .layer_exact_work import bound, exact_trials, scaled

SIZES = ((1, 1), (1, 2), (2, 2))


def combine(trials, rates):
    """Keep one primal column. Sum the dual columns per reference area."""
    if not trials or set(trials) != set(rates):
        raise ValueError("one signed coefficient per footprint")
    t, u, c = next(iter(trials.values()))
    fields, coeff = u.copy(), c.copy()
    fields[..., 1] = coeff[:, 1] = Q()
    for shape, (n, v, d) in trials.items():
        if t != n or not np.array_equal(u[..., 0], v[..., 0]):
            raise ValueError("one common primal displacement is required")
        factor = Q(rates[shape])/(shape[0]*shape[1])
        fields[..., 1] += factor*v[..., 1]
        coeff[:, 1] += factor*d[:, 1]
    return t, fields, coeff


def study():
    trials = {s: exact_trials(True, True, s, False) for s in SIZES}
    for a, b in combinations(SIZES, 2):
        trial = combine({a: trials[a], b: trials[b]}, {a: 1, b: -1})
        result, _ = bound(*trial, True)
        yield dict(first=a, second=b, difference_Pa=scaled(result, 1440000))


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False), flush=True)
