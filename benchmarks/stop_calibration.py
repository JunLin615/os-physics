"""Synthetic single-vertex monitor with an independently integrated pressure law."""
import argparse
from copy import deepcopy
import json
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

from os_physics import solve


def displacement(force):
    def balance(u):
        # Integrate in the free vertex's barycentric coordinate t. The
        # slice density is 2 A (1-t), the virtual displacement weight t.
        start = min(9.e-6/u, 1.) if u else 1.
        pressure = quad(lambda t: (u*t-9.e-6)*t*(1.-t), start, 1., epsabs=1.e-23)[0]
        return 1.e4*u+1.e7*pressure-force
    return brentq(balance, 0., 3.e-5, xtol=1.e-18)


def case(depth, mismatch=False):
    seed = json.loads((Path(__file__).parents[1]/"examples/stop_gap_range.json").read_text())

    def job(force, offset):
        item = deepcopy(seed["experiments"]["axial"])
        item["structure"]["loads_N"][1][0] = force
        center = displacement(force)+2.e-8+offset
        item["observed_m"]["extension"] = [center-5.e-9, center+5.e-9]
        return item

    return dict(kind="stop_gap_range", depth=depth, gap_m=[8.8e-6, 9.2e-6],
                source="Synthetic pressure quadrature, 20 nm additive zero and 5 nm half-width"
                       + (" with +100 nm held offset" if mismatch else ""),
                stiffness_N_m3=[7.e10, 1.3e11], zero_m=[-5.e-8, 5.e-8],
                experiments={str(f): job(f, 0.) for f in (.08, .10, .14)},
                holdouts={str(f): job(f, 1.e-7 if mismatch else 0.) for f in (.12, .18)})


def summary(result):
    data = {key: value for key, value in result.items() if key.startswith("possible_") or key == "solves"}
    for label in ("boxes", "holdouts"):
        rows = result[label]
        data[label] = {k: sum(row["status"] == k for row in rows)
                       for k in ("inside", "unresolved", "excluded")}
    for name in ("0.12", "0.18"):
        held = [row["experiments"][name] for row in result["holdouts"]]
        if held and all("readings" in row for row in held):
            pairs = [next(iter(row["readings"].values()))["predicted_m"] for row in held]
            data["prediction_m_at_"+name] = [min(a for a, b in pairs), max(b for a, b in pairs)]
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depth", type=int, default=6)
    parser.add_argument("--mismatch", action="store_true")
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    model = case(args.depth, args.mismatch)
    print(json.dumps(model if args.emit else summary(solve(model)), allow_nan=False))
