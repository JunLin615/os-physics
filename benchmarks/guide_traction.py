"""Distributed spring residual at an exactly equilibrated cubic pixel trace."""
import argparse
import json

from os_physics.elastic_roundoff import _dot
from os_physics.guide_front import generalized, pressure_budget
from .guide_relaxation import F, L, W, E, K, system, study
from .guide_front import compare


def check(row, depth):
    _, data = system(row["n"], row["bias"], row["slope"], row["axial"], row["transverse"])
    report = compare(row, depth)
    evidence = residual_budget(row, data, row["solution_m"], depth)
    radius = evidence["bound"]["radius_N"]
    for face in report["faces"]:
        a, b = face["force_N"]
        face["residual_N"] = max(0, a-radius), b+radius
        face["intersection_N"] = [max(face["rebalanced_N"][0], face["residual_N"][0]),
                                  min(face["rebalanced_N"][1], face["residual_N"][1])]
    return dict(**evidence, **report)


def residual_budget(row, data, u, depth):
    """Independent of pixel stationarity, valid at arbitrary trace coefficients."""
    width = row["axial"]+1
    trace = [u[i:i+width] for i in range(0, len(u), width)]
    forces = [generalized(W, K, row["n"], trace, F*L/(E*W**2), direction=s, depth=depth)
              for s in (1, -1)]
    matrix = data["stiffness_N_m"]
    residual = []
    for f, a, left, right in zip(data["load_N"], matrix, *forces, strict=True):
        value = f-_dot(a, u)
        residual.append([value-left[j]-right[j] for j in (1, 0)])
    bound = pressure_budget(matrix, residual, W**2, K)
    return dict(residual_N=residual, generalized_N=forces, bound=bound)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pixels", nargs="+", type=int, default=[8, 16])
    parser.add_argument("--depth", type=int, default=3)
    args = parser.parse_args()
    cases = []
    for n in args.pixels:
        for a, b in ((1, 0), (1, 1), (0, 16), (0, -16)):
            row = study(n, a, b, 3, 3)
            if row["verified"]:
                row["distributed"] = check(row, args.depth)
            cases.append(row)
    print(json.dumps(cases, default=str, allow_nan=False))
