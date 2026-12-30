"""Exact Rayleigh quotients of stored binary64 modes on binary64 Ritz matrices."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np

from .base_probe_cross_replay import prepare, study as propagate
from .base_probe_reversal import COUNT, patch_system, patch_project


def integers(values):
    ratios = [float(x).as_integer_ratio() for x in values]
    scale = max(b for _, b in ratios)
    return [a*(scale//b) for a, b in ratios], scale


def quadratic(matrix):
    """Prepare the nonzero upper triangle of a symmetric binary64 matrix."""
    if matrix.dtype != np.float64 or not np.array_equal(matrix, matrix.T):
        raise ValueError("require symmetric binary64 matrix")
    i, j = np.triu(matrix).nonzero()
    unique, locations = np.unique(matrix[i, j], return_inverse=True)
    weights, scale = integers(unique)
    terms = [(r, s, weights[k]*(1 if r == s else 2))
             for r, s, k in zip(i.tolist(), j.tolist(), locations.tolist(), strict=True)]

    def evaluate(x):
        if x.shape != (len(matrix),) or x.dtype != np.float64:
            raise ValueError("require matching binary64 vector")
        v, denominator = integers(x)
        return Q(sum(w*v[r]*v[s] for r, s, w in terms), scale*denominator**2)

    return evaluate


def study(first, second, *, low=5, high=7, count=COUNT):
    values = {}
    checks = []
    systems = {}
    for p in (low, high):
        system = systems[p] = patch_system(p)
        mass, stiffness = [quadratic(system[k]) for k in ("mass", "stiffness")]
        for tag, archive in (("first", first), ("second", second)):
            x = archive[f"vectors_{p}"][:, :2]
            square = archive[f"square_{p}"][:2]
            quotients = [stiffness(v)/mass(v) for v in x.T]
            differences = [q-Q(float(s)) for q, s in zip(quotients, square, strict=True)]
            checks.append(dict(archive=tag, degree=p, quotient_per_s2=list(map(str, quotients)),
                               approximate_change_per_s2=list(map(float, differences))))
            values[tag, p] = np.array(quotients, float)

    trials = []
    for tag, archive, other in (("first", first, second), ("second", second, first)):
        def modes(p, cut):
            return patch_project(systems[p], archive[f"square_{p}"], archive[f"vectors_{p}"], cut)

        fixed = prepare(low, high, count, resolver=modes)
        for option in ("original", "swap_first", "swap_second", "swap_pair", "quotients"):
            data = dict(fixed)
            for p, key in ((low, "retained"), (high, "full")):
                square = fixed[key+"_square"].copy()
                if option == "quotients":
                    square[:2] = values[tag, p]
                elif p == high:
                    for i in {"original": (), "swap_first": (0,), "swap_second": (1,),
                              "swap_pair": (0, 1)}[option]:
                        square[i] = other[f"square_{p}"][i]
                if np.any(np.diff(square) < 0):
                    raise ValueError("substitution crosses a neighbor")
                data[key+"_square"] = square
                data[key+"_damping"] = 20+.0001*square
            trials.append(dict(archive=tag, change=option, report=propagate(data, [0., 398.3])))
    return dict(checks=checks, trials=trials)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first")
    parser.add_argument("second")
    args = parser.parse_args()
    with np.load(args.first, allow_pickle=False) as one, np.load(args.second, allow_pickle=False) as two:
        print(json.dumps(study(one, two), allow_nan=False))
