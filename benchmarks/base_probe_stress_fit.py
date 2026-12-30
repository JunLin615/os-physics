"""Propose self-equilibrated stress corrections numerically, score them exactly."""
from fractions import Fraction as Q
from itertools import product
from math import gcd, lcm, prod

import numpy as np
from scipy.linalg import pinvh
from scipy.sparse import csr_matrix

from .base_probe_airy import airy, mixed


def integer_vector(field):
    common = lcm(*(x.denominator for x in field.values()))
    units = {k: int(x*common) for k, x in field.items()}
    divisor = gcd(*units.values())
    return {k: v//divisor for k, v in units.items()}


def correction(order, time_modes):
    """Return a lower bound on the work removable in the polynomial space."""
    if type(order) is not int or order < 1 or type(time_modes) is not int or time_modes < 1:
        raise ValueError("positive integral space and time counts required")
    vectors = [integer_vector(make(i, j, index))
               for make in (airy, mixed) for i, j in ((0, 1), (0, 2), (1, 2))
               for index in product(range(order), repeat=3)]
    locations = sorted({k for v in vectors for i, j, k in v})
    weights = [prod(2*n+1 for n in k) for k in locations]
    common = lcm(*weights)
    # For diagonal entries the trace couples all three normal stresses.
    keys = [(i, j, k) for k in locations for i, j in product(range(3), repeat=2)]
    lookup = {k: a for a, k in enumerate(keys)}
    entries = [(lookup[k], a, v) for a, field in enumerate(vectors) for k, v in field.items()]
    row, col, values = zip(*entries)
    basis = csr_matrix((np.asarray(values, float), (row, col)), shape=(len(keys), len(vectors)))
    dual = basis.tolil()
    for offset, weight in enumerate(weights):
        start = offset*9
        block = basis[start:start+9].toarray()
        block[::4] -= block[::4].sum(axis=0)/5
        dual[start:start+9] = block/weight
    dual = dual.tocsr()
    gram = (dual.T @ basis).toarray()
    scale = 1/np.sqrt(np.diag(gram))
    inverse = scale[:, None]*pinvh(scale[:, None]*gram*scale, rtol=1e-12)*scale

    def subtract(stress):
        gains = Q(0)
        for t in range(time_modes):
            data = [stress[i][j].get(k+(t,), 0) for i, j, k in keys]
            if not any(data):
                continue
            estimate = inverse @ (dual.T @ np.asarray(data, float))
            denom = lcm(*(x.denominator for x in data))*10**18
            coeff = [round(Q(float(c))*denom) for c in estimate]
            trial = [0]*len(keys)
            for a, b, v in entries:
                trial[a] += v*coeff[b]
            # 2 <stress,trial> - <trial,trial> in the complementary metric.
            delta = [2*int(x*denom)-y for x, y in zip(data, trial)]
            total = 0
            for offset, weight in enumerate(weights):
                start = offset*9
                a, b = trial[start:start+9], delta[start:start+9]
                total += (common//weight)*(5*sum(x*y for x, y in zip(a, b))
                                          -sum(a[::4])*sum(b[::4]))
            gains += Q(max(0, total), common*denom**2*(2*t+1))
        return gains

    return subtract
