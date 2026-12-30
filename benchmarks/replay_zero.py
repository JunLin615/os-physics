"""Independent controls for the four zero comparisons in replay_decisions."""
from fractions import Fraction as Q
import json
import csv

from benchmarks.base_gauges import request as base
from benchmarks.replay_studies import ROOT
from benchmarks.window_survey import request as survey
from os_physics.project import run


def cross(a, b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def centered(rows):
    if len(rows) != 3 or any(len(row) != 3 for row in rows):
        raise ValueError("expected three Cartesian triples")
    rows = [[Q(x) for x in row] for row in rows]
    mean = [sum(col)/3 for col in zip(*rows)]
    return [[x-y for x, y in zip(row, mean)] for row in rows]


def rotation(nodes_m, displacement_m):
    """Exact infinitesimal fit over a full uniform P1 triangle, binary inputs."""
    points, values = centered(nodes_m), centered(displacement_m)
    # Mean of lambda_i lambda_j is (1+delta_ij)/12. Centering removes
    # the common part. The remaining 1/12 cancels from both moments.
    inertia = [[sum((dot(p, p) if i == j else 0)-p[i]*p[j] for p in points)
                for j in range(3)] for i in range(3)]
    moment = list(map(sum, zip(*(cross(p, u) for p, u in zip(points, values)))))
    determinant = dot(inertia[0], cross(inertia[1], inertia[2]))
    if not determinant:
        raise ValueError("collinear triangle")
    return [dot(moment, cross(inertia[i-2], inertia[i-1]))/determinant for i in range(3)]


def balance(heat, index):
    """Residual of the returned ledger, excluding integration and fit error."""
    terms = [Q(heat[key][index]) for key in
             ("exported_J", "bath_loss_J", "liquid_storage_J", "wall_storage_J")]
    terms.append(-Q(heat["heater_J"][index]))
    total = sum(map(abs, terms))
    return dict(reported_J=heat["imbalance_J"][index], ledger_J=float(sum(terms)),
                absolute_sum_J=float(total), fraction=float(abs(sum(terms))/total) if total else None)


def slope_covariance(case):
    """Exact orthogonal slope contrasts, equal noise and common references."""
    rows = list(csv.DictReader(case["csv_text"].splitlines()))
    sigma, = {Q(r["sigma_m"]) for r in rows}
    for values in case["shared_m"].values():
        if len({values[r["id"]] for r in rows}) != 1:
            raise ValueError("nonuniform reference")
    weights = []
    for key in ("x_m", "y_m"):
        x = [Q(r[key]) for r in rows]
        delta = [v-sum(x)/len(x) for v in x]
        weights.append([v/dot(delta, delta) for v in delta])
    if dot(*weights) or case["remove"] != "plane":
        raise ValueError("need orthogonal centered plane columns")
    return [[sigma**2*dot(u, v) for v in weights] for u in weights]


def check(tank_case):
    case = base()
    gauges = run(case, "base_gauges")
    nodes = case["gauges"]["yz"]["triangles"][0]
    omega = rotation([case["structure"]["nodes_m"][i] for i in nodes],
                     [gauges["response"]["relative_m"][8][i] for i in nodes])
    array = json.loads((ROOT/"studies/patch_array.json").read_text())
    patch = array["sensors"]["side"]
    side = rotation(patch["surface"]["nodes_m"], patch["displacement_m"][1])
    fitted = run(array, "patch_array")["sensors"]["side"]
    window = run(survey(), "window_survey")
    # Square sampled at (+/-3,+/-3) mm. Equal independent 1 nm noise.
    # Both slope contrasts annihilate the common reference offset.
    covariance = slope_covariance(survey())
    heat = run(tank_case, "tank_scale")["holdout"]["heat"]
    return dict(yz_z_rad=[gauges["gauges"]["yz"]["pose"]["rotation_rad"][8][2], float(omega[2])],
                side_x_rad=[fitted["rotation_rad"][1][0], float(side[0])],
                gradient_covariance=[window["datum"]["covariance"][1][2], float(covariance[0][1])],
                gradient_variance=[window["datum"]["covariance"][1][1], float(covariance[0][0])],
                holdout=balance(heat, 14))


if __name__ == "__main__":
    import argparse
    from pathlib import Path
    from os_physics.project import loads
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tank_project", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(loads(args.tank_project.read_text())["case"]), allow_nan=False))
