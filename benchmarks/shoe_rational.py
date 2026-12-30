"""Round exact solutions of each stored unscaled Newton equation independently."""
import argparse
from copy import deepcopy
from fractions import Fraction
import json
from pathlib import Path

from .shoe_first_update import trace
from os_physics.project import loads


def eliminate(a, b):
    n = len(b)
    aug = [r+[f] for r, f in zip(a, b)]
    for i in range(n):
        pivot = max(range(i, n), key=lambda j: abs(aug[j][i]))
        aug[i], aug[pivot] = aug[pivot], aug[i]
        scale = aug[i][i]
        if not scale:
            raise ValueError("singular equation")
        aug[i] = [v/scale for v in aug[i]]
        for j in range(n):
            if j != i and aug[j][i]:
                aug[j] = [u-aug[j][i]*v for u, v in zip(aug[j], aug[i])]
    exact = [r[-1] for r in aug]
    return exact


def linear(row):
    """Small rational elimination on exact binary64 inputs, lengths in m."""
    a = [list(map(Fraction, values)) for values in row["matrix"]]
    b = list(map(Fraction, row["rhs"]))
    x = list(map(Fraction, row["step"]))
    n = len(b)
    if not 0 < n <= 24 or len(a) != n or any(len(r) != n for r in a) or len(x) != n:
        raise ValueError("expected small square system")

    def residual(step):
        return max(abs(sum(v*u for v, u in zip(r, step))-f) for r, f in zip(a, b))

    exact = eliminate(a, b)
    if residual(exact):
        raise ArithmeticError("nonzero rational residual")
    rounded = list(map(float, exact))
    return dict(rounded_m=rounded, native_residual_N=float(residual(x)),
                rounded_residual_N=float(residual(list(map(Fraction, rounded)))),
                native_error_m=float(max(abs(v-u) for v, u in zip(x, exact))))


def audit(frozen):
    baseline = trace(frozen, swap_bulk=True)
    if len(baseline["solves"]) != 2:
        raise ValueError("expected two increments")
    for key in ("matrix", "rhs"):
        if baseline["solves"][0][key] != frozen["solves"][0][key]:
            raise ValueError("different initial equation")
    trials = []
    # Re-form equation 2 after replacing increment 1, including line search.
    for first in (False, True):
        current = deepcopy(baseline)
        one = linear(current["solves"][0])
        if first:
            current["solves"][0]["step"] = one["rounded_m"]
            current = trace(current, 1, swap_bulk=True)
        if len(current["solves"]) != 2:
            raise ValueError("changed iteration count")
        two = linear(current["solves"][1])
        for second in (False, True):
            if second:
                current["solves"][1]["step"] = two["rounded_m"]
                current = trace(current, 2, swap_bulk=True)
            value = current["mismatch_Pa"]
            trials.append(dict(replaced=[first, second], increments=[one, two],
                               mismatch_Pa=value, accepts_at_3e_minus_8_Pa=value <= 3e-8,
                               accepts_default=value <= .01))
    return trials


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bulk", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(loads(args.bulk.read_text())), allow_nan=False))
