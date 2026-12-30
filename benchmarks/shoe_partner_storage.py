"""Check energy conservation in a frozen paired-stroke response bank."""
import argparse
from fractions import Fraction as Q
import json
import math

import numpy as np

from .shoe_partner_local_history import responses


def upward(x):
    y = float(x)
    return math.nextafter(y, math.inf) if Q(y) < x else y


def defects(state):
    """Exact rational bounds for the represented modal coefficients.

    Each row gives the unit impulse gain for one surface node and each
    column selects total storage at one subsequent save.
    """
    z, surface, modal = state
    rational = np.vectorize(Q, otypes=[object])
    rates = rational(z)
    if max(rates) >= 1:
        raise ValueError("expected decaying modes or dimensionless growth below one")
    u = rational(surface)
    output = rational(modal[4::5])
    # |exp(t z)-1| for 0 <= t <= 1. Allow a small positive stored
    # exponent on the nominally constant mode.
    change = np.array([min(Q(1),-v) if v <= 0 else v/(1-v) for v in rates], dtype=object)
    at_end = u @ output.T - 1
    drift = abs(u) @ (abs(output)*change).T
    return at_end, drift


def audit(rows, grid, work_upper_J):
    """Conditional storage deviation for nonnegative normalized nodal loads."""
    if len(grid) != 3 or any(type(v) is not int or v < 1 for v in grid):
        raise ValueError("positive integer depth, plane and step counts required")
    work_upper_J = list(work_upper_J)
    work = [Q(x) for x in work_upper_J]
    n = len(rows)-1
    if n < 1 or len(work) != n or min(work) < 0:
        raise ValueError("one nonnegative work upper bound per leg required")
    result = []
    totals = [Q()]*n
    for j, leg in enumerate(responses(rows,*grid)):
        worst = [Q()]*(n-j)
        steps = []
        for state in leg:
            offset, drift = defects(state)
            targets = []
            for i, (a,b) in enumerate(zip(offset.T,drift.T,strict=True)):
                radius = max(abs(a)+b)
                worst[i] = max(worst[i],radius)
                targets.append(dict(target_leg=j+i, zero_age_max=upward(max(abs(a))),
                                    drift_max=upward(max(b)), combined_max=upward(radius),
                                    exact_at_zero_age=sum(v==0 for v in a), nodes=len(a)))
            steps.append(targets)
        for i, bound in enumerate(worst):
            totals[j+i] += work[j]*bound
        result.append(steps)
    return dict(grid=grid, work_upper_J=list(work_upper_J), sources=result,
                storage_defect_upper_J=list(map(upward,totals)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    parser.add_argument("history",help="local history on this path with the same stroke settings")
    parser.add_argument("--grid",nargs=3,type=int,metavar=("DEPTH","PLANE","STEPS"),required=True)
    args = parser.parse_args()
    with open(args.path,encoding="utf8") as f:
        rows = json.load(f)
    with open(args.history,encoding="utf8") as f:
        history = json.load(f)
    if history["pair_flags"] != [row.get("pair_exceeded") for row in rows]:
        parser.error("mismatched pairing flags")
    result = audit(rows,args.grid,[step["work_J"][1] for step in history["history"]])
    print(json.dumps(result,allow_nan=False))
