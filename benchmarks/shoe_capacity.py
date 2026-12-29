"""Hold the transferred shoe temperature fixed while changing sensible heat capacity."""
import argparse
import json

import numpy as np

from .shoe_face import study
from .shoe_face_mesh import prolong
from .shoe_face_rates import heat_capacity, integrate
from .shoe_folds import dense_coupon
from .shoe_tree import FAILURES


def compare(initial_K, divisions, rtol=1e-7):
    start = prolong(initial_K, divisions)
    _, P, volume, _ = dense_coupon(nodal=True, divisions=divisions)
    result = dict(divisions=divisions, initial_K=start.tolist(), rtol=rtol)
    for scheme in ("lumped", "consistent"):
        capacity = heat_capacity(P, volume, scheme)
        row = result[scheme] = dict(initial_heat_J=float((capacity @ (start-300)).sum()))
        try:
            holds = integrate(start, rtol, divisions=divisions, scheme=scheme)
            for hold in holds:
                delta = capacity @ (np.array(hold["end_K"])-start)
                hold["sensible_change_J"] = float(delta.sum())
                hold["inferred_work_J"] = hold["cumulative_inward_J"]-float(delta.sum())
                hold["range_K"] = [min(hold["end_K"]), max(hold["end_K"])]
            row["holds"] = holds
        except FAILURES as exc:
            row["unresolved"] = str(exc)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, nargs="+", default=[1,2])
    parser.add_argument("--trial", type=int, choices=range(3), default=1)
    parser.add_argument("--rtol", type=float, default=1e-7)
    args = parser.parse_args()
    trial = study()["trials"][args.trial]
    for n in args.divisions:
        row = dict(trial=trial, divisions=n)
        if "end_K" in trial:
            try:
                row.update(compare(trial["end_K"], n, args.rtol))
            except FAILURES as exc:
                row["unresolved"] = str(exc)
        print(json.dumps(row, allow_nan=False), flush=True)
