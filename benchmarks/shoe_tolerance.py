"""Temporal sensitivity after bath switches at fixed discrete initial states."""
import argparse
import json
from math import fsum

import numpy as np

from os_physics.polynomial_exposure import exposure
from .shoe_absolute import absolute
from .shoe_face import study
from .shoe_face_rates import integrate
from .shoe_tree import FAILURES


def hot_time(sol, degree, depth):
    """Charge substeps too narrow for distinct interpolation nodes in full."""
    bounds, narrow = [], []
    for a, b in zip(sol.ts, sol.ts[1:]):
        if b-a <= 32*max(abs(np.spacing(a)), abs(np.spacing(b))):
            narrow.append(float(b-a))
            continue
        row = exposure([a, b], lambda t: sol(t)[:-1]+300, degree, 320.,
                       depth=depth, guard=1e-10)
        bounds.append(row["duration_s"])
    lo = fsum(pair[0] for pair in bounds)
    hi = fsum([pair[1] for pair in bounds]+narrow)
    return dict(duration_s=[lo, hi], unresolved_s=hi-lo, degree=degree, depth=depth,
                threshold=320., guard=1e-10, narrow_steps=len(narrow), narrow_s=fsum(narrow))


def trace(initial_K, method, rtol, steps, *, divisions=1, fraction=.5,
          hold_s=.025, cycles=1, depth=20):
    if method not in ("DOP853", "Radau"):
        raise ValueError("unsupported dense output")
    if any(type(n) is not int or n < 1 for n in (steps, cycles)):
        raise ValueError("positive integer steps and cycles required")
    rows, history = [], []
    result = dict(method=method, rtol=rtol, max_step_s=hold_s/steps, holds=rows)
    try:
        integrate(initial_K, rtol, divisions=divisions, consistent_fraction=fraction,
                  method=method, max_step_s=hold_s/steps, observe=history.append,
                  completed=rows.append, baths_K=(290., 320.)*cycles+(290.,), hold_s=hold_s)
    except FAILURES as exc:
        result["unresolved"] = str(exc)
    for row, sol in zip(rows, history):
        row["accepted_steps"] = len(sol.ts)-1
        try:
            row["hot"] = hot_time(sol, 7 if method == "DOP853" else 3, depth)
        except FAILURES as exc:
            row["hot_unresolved"] = str(exc)
    return result


def changes(rows, signs):
    """Signed contrast of completed holds, including interval subtraction."""
    end = np.asarray(signs) @ np.asarray([r["end_K"] for r in rows])
    delta = dict(max_abs_end_K=float(np.max(abs(end))),
                 inward_J=fsum(s*r["cumulative_inward_J"] for r, s in zip(rows, signs)),
                 area_m2=fsum(s*r["area_m2"] for r, s in zip(rows, signs)))
    if all("hot" in row for row in rows):
        terms = [row["hot"]["duration_s"][::s] for row, s in zip(rows, signs)]
        delta["hot_s"] = [fsum(s*pair[i] for pair, s in zip(terms, signs)) for i in (0, 1)]
    return delta


def compare(initial_K, *, crossed=False, **kwargs):
    design = ((1e-6, 1), (1e-6, 8), (1e-9, 1), (1e-9, 8))
    if not crossed:
        design = (design[0], design[-1])
    runs = [trace(initial_K, method, tol, steps, **kwargs)
            for method in ("DOP853", "Radau")
            for tol, steps in design]
    # Compare only matching, completed holds. Keep both absolute solutions.
    for run in runs[:-1]:
        for row, ref in zip(run["holds"], runs[-1]["holds"]):
            row["minus_fine_Radau"] = changes([row, ref], [1, -1])
    if crossed:
        for start in (0, 4):
            block = runs[start:start+4]
            for i, j, key in ((1, 0, "cap_change"), (3, 2, "cap_change"),
                              (2, 0, "tolerance_change"), (3, 1, "tolerance_change")):
                for row, ref in zip(block[i]["holds"], block[j]["holds"]):
                    row[key] = changes([row, ref], [1, -1])
            for rows in zip(*(run["holds"] for run in block)):
                rows[-1]["interaction"] = changes(rows, [1, -1, -1, 1])
    return runs


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--divisions", type=int, default=1)
    p.add_argument("--cycles", type=int, default=1)
    p.add_argument("--hold-s", type=float, default=.025)
    p.add_argument("--fraction", type=float, default=.5)
    p.add_argument("--crossed", action="store_true")
    args = p.parse_args()
    seed = study()["trials"][2]
    result = dict(settings=vars(args), seed=seed, branches={})
    if "end_K" in seed:
        target = absolute(seed["end_K"], divisions=args.divisions, fraction=args.fraction)["target"]
        result["target"] = target
        for label in ("detached", "lower", "upper"):
            if "end_K" in target[label]:
                result["branches"][label] = compare(target[label]["end_K"], **vars(args))
    print(json.dumps(result, allow_nan=False))
