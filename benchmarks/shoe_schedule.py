"""Move two bath switches independently while keeping a fixed observation horizon."""
import argparse
from itertools import product
import json
from math import fsum

import numpy as np

from .shoe_absolute import absolute
from .shoe_face import study
from .shoe_face_rates import integrate
from .shoe_tolerance import changes, hot_time
from .shoe_tree import FAILURES


def schedule(initial_K, hold_s=.025, offset_s=.001, *, method="DOP853", rtol=1e-9,
             divisions=1, fraction=.5):
    if (not 0 < 3*hold_s < np.inf or not 0 <= offset_s < hold_s/2
            or method not in ("DOP853", "Radau")):
        raise ValueError("need positive holds, offsets below half a hold and a supported method")
    shifts = (0., -offset_s, offset_s) if offset_s else (0.,)
    rows = []
    for first, second in product(shifts, repeat=2):
        times = [0., hold_s+first, 2*hold_s+second, 3*hold_s]
        durations = np.diff(times).tolist()
        holds, dense = [], []
        row = dict(offsets_s=[first, second], times_s=times, durations_s=durations, holds=holds)
        rows.append(row)
        try:
            integrate(initial_K, rtol, method=method, divisions=divisions,
                      consistent_fraction=fraction, hold_s=durations, max_step_s=hold_s/8,
                      observe=dense.append, completed=holds.append)
            last = holds[-1].copy()
            row["final"] = last
            for h, sol in zip(holds, dense):
                h["hot"] = hot_time(sol, 7 if method == "DOP853" else 3, 20)
            last["hot"] = dict(duration_s=[fsum(h["hot"]["duration_s"][k] for h in holds)
                                           for k in (0, 1)])
        except FAILURES as exc:
            row["unresolved"] = str(exc)
        if row is not rows[0] and "final" in row and "final" in rows[0]:
            row["minus_nominal"] = changes([row["final"], rows[0]["final"]], [1, -1])
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offset-s", type=float, default=.001)
    parser.add_argument("--hold-s", type=float, default=.025)
    parser.add_argument("--method", choices=["DOP853", "Radau"], default="DOP853")
    parser.add_argument("--divisions", type=int, default=1)
    parser.add_argument("--fraction", type=float, default=.5)
    parser.add_argument("--rtol", type=float, default=1e-9)
    args = parser.parse_args()
    seed = study()["trials"][2]
    result = dict(settings=vars(args), seed=seed, branches={})
    if "end_K" in seed:
        target = absolute(seed["end_K"], divisions=args.divisions, fraction=args.fraction)["target"]
        result["target"] = target
        for name in ("detached", "lower", "upper"):
            if "end_K" in target[name]:
                result["branches"][name] = schedule(target[name]["end_K"], **vars(args))
    print(json.dumps(result, allow_nan=False))
