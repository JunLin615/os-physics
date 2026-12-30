"""Revisit mean-temperature intervals containing a detected stationary power."""
import argparse
import json

import numpy as np

from scipy.optimize import root

from .feedback_solid import absorb
from .feedback_solid_film import crossings, kernel, _scan


def verify(G, watts, state):
    """Re-solve at fixed watts, without constraining the mean."""
    initial = np.array(state["temperature_K"])-300.
    ones = np.ones(len(G))

    def residual(d):
        return d-G @ absorb(watts*ones, np.zeros_like(d), 300.+d)

    fit = root(residual, initial, tol=1.e-10)
    if not fit.success or abs(fit.fun).max() > 1e-7:
        raise RuntimeError(f"fixed power unresolved: {fit.message}")
    return dict(fixed_mean_K=float(300.+fit.x.mean()),
                max_difference_K=float(abs(initial-fit.x).max()),
                fixed_residual_K=float(abs(fit.fun).max()))


def split(m, modes, rises, watts):
    G = kernel(m, modes)
    result = _scan(G, m, modes, rises, watts)
    refined = []
    result["split_intervals"] = refined
    for turn in result["turns"]:
        if "unresolved" in turn:
            continue
        low, high = turn["bracket_K"]
        if not low < turn["mean_K"] < high:
            continue
        a, b = [r for r in result["rows"] if r["mean_K"] in (low, high)]
        left, right = a["incident_W"]-watts, b["incident_W"]-watts
        if left*right <= 0:
            continue
        if left*(turn["incident_W"]-watts) > 0:
            continue
        if turn["incident_W"] == watts:
            pair = [dict(turn)]
        else:
            pair = list(crossings(G, (a, turn, b), "incident_W", watts))
        for state in pair:
            if "unresolved" not in state:
                try:
                    state.update(verify(G, watts, state))
                except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
                    state["fixed_unresolved"] = str(exc)
        refined.append(dict(bracket_K=[low, high], turn_K=turn["mean_K"],
                            turn_W=turn["incident_W"], candidates=pair))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m", type=int, nargs="+", default=[4, 6, 8])
    parser.add_argument("--modes", type=int, default=256)
    parser.add_argument("--watts", type=float, default=4.003)
    parser.add_argument("--rises", nargs="+", type=float, default=np.arange(1., 21., .5).tolist())
    args = parser.parse_args()
    for m in args.m:
        print(json.dumps(split(m, args.modes, args.rises, args.watts), allow_nan=False), flush=True)
