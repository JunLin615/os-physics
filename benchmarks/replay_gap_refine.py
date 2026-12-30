"""Iteratively refine only the detached coupon solve with exact stored residuals."""
import argparse
from fractions import Fraction as Q
import json
from math import ulp
from unittest.mock import patch

import numpy as np

from benchmarks.replay_gap_field import coupon, reference, solve, trace
from os_physics import _sparse


def refine(operator, rhs, direct, count):
    """Retain rational updates, rounding the residual only for the next solve."""
    csr = operator.tocsr()
    x = list(map(Q, direct(rhs).tolist()))
    entries = list(map(Q, csr.data.tolist()))
    values = []
    for step in range(count+1):
        residual = [Q(float(b))-sum(entries[k]*x[csr.indices[k]]
                                    for k in range(csr.indptr[i], csr.indptr[i+1]))
                    for i, b in enumerate(rhs)]
        values.append(float(max(map(abs, residual))))
        if step != count:
            delta = direct(np.array(residual, dtype=float))
            x = [a+Q(float(b)) for a, b in zip(x, delta)]
    return np.array(x, dtype=float), values


def audit(offset=25, steps=2):
    if type(steps) is not int or steps < 0:
        raise ValueError("use a nonnegative step count")
    gap = 2.4e-6+offset*ulp(2.4e-6)
    model = coupon()
    del model["anchors"]["right"]["stop"]
    original = solve(model)
    native = _sparse.factor
    records = []

    def capture(matrix, hint):
        direct = native(matrix, hint)
        if not hint.startswith("check rigid modes"):
            return direct

        def corrected(rhs):
            result, history = refine(matrix, rhs, direct, steps)
            records.append(history)
            return result
        return corrected

    with patch.object(_sparse, "factor", capture):
        improved = solve(model)
    if len(records) != 1:
        raise ValueError("expected one detached structural solve")
    return dict(gap_hex=gap.hex(), represented=reference(gap, True),
                before=trace(original, gap), residual_inf_N=records[0],
                after_rounding=trace(improved, gap))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offset", type=int, default=25)
    parser.add_argument("--steps", type=int, default=2)
    print(json.dumps(audit(**vars(parser.parse_args())), allow_nan=False))
