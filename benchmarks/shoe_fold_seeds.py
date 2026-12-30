"""Probe the width of a false warm acceptance region on the actual assembly."""
import argparse
from fractions import Fraction as F
import json

from .shoe_branches import model
from .shoe_residual_bands import BETA, FOLD, study
from os_physics.stop_starts import compare


def request(divisions=1, shorter_s=F(1, 10**10)):
    case = model(1, 0., divisions=divisions)
    case["times_s"] = [0., float(FOLD-shorter_s)]
    spec = case["stop_feedback"]
    del spec["reversible_tolerance_W"]
    spec["max_iterations"] = 1
    return dict(model=case, initial_Pa=[float(5*BETA+x) for x in (-280, -270, 0, 270, 280)],
                tolerances_Pa=[.01, .0001], iteration_traces=True)


def scan(divisions=1, shorter_s=F(1, 10**10)):
    case = request(divisions, shorter_s)
    result = compare(**case)
    dt = FOLD-shorter_s
    q = 2_000_000/dt
    for row in result["trials"]:
        p = F(row["initial_Pa"])
        change = BETA*(20*p/(q+p)-5)-p
        row.update(ideal_change_Pa=float(change), ideal_accepts=abs(change) <= F(row["tolerance_Pa"]))
    return dict(result, divisions=divisions, reference=study(dt))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--divisions", type=int, default=1)
    p.add_argument("--shorter-s", type=F, default=F(1, 10**10))
    p.add_argument("--emit", action="store_true")
    args = vars(p.parse_args())
    emit = args.pop("emit")
    print(json.dumps((request if emit else scan)(**args), allow_nan=False))
