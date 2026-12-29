"""Full factorial thermometer errors and a separate common bath calibration shift."""
from copy import deepcopy
from itertools import product
import json

import numpy as np

from .probe_joint import study
from os_physics.identify import solve


def trial(case, signs, shift):
    data = deepcopy(case)
    training = [row for run in data["experiments"] if not run["holdout"]
                for row in run["observations"]]
    for row, sign in zip(training, signs, strict=True):
        row["value"] += sign*row["sigma"]
    for run in data["experiments"]:
        run["model"]["convection"][0][2] += shift
    result = solve(**data)
    if not result["locally_identifiable"]:
        raise ValueError("rank deficient fit")
    return result


def compare(case, scenarios):
    rows = []
    for signs, shift in scenarios:
        row = dict(signs=signs, bath_shift_K=shift)
        try:
            result = trial(case, signs, shift)
            row.update(estimates=result["estimates"], error_K=[r["error"] for r in result["holdout"]])
        except (ValueError, ArithmeticError, RuntimeError) as exc:
            row.update(unresolved=str(exc))
        rows.append(row)
    missing = sum("unresolved" in r for r in rows)
    report = dict(rows=rows, unresolved_fraction=missing/len(rows))
    if not missing:
        errors = np.array([r["error_K"] for r in rows])
        report.update(mean_K=errors.mean(axis=0).tolist(), std_K=errors.std(axis=0).tolist())
    return report


def report(sigma_K=.02, bath_shift_K=.5):
    case = study()
    for run in case["experiments"]:
        for row in run["observations"]:
            row["sigma"] = sigma_K
    nominal = solve(**case)
    return dict(sigma_K=sigma_K, linear_K=[r["parameter_std"] for r in nominal["holdout"]],
                sensor=compare(case, ((signs, 0.) for signs in product((-1, 1), repeat=4))),
                bath=compare(case, [((0,)*4, s*bath_shift_K) for s in (-1, 1)]))


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False))
