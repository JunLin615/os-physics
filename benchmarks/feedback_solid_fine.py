"""Recompute a local symmetric turn and neighboring power crossings on finer cells."""
import argparse
import json

import numpy as np

from .feedback_solid_film import crossings, kernel, solve_mean
from .feedback_solid_split import verify


def study(m, modes, watts=3.995, rises=(17.4, 17.7)):
    if len(rises) != 2 or not 0 < rises[0] < rises[1] < 60 or not 0 < watts < np.inf:
        raise ValueError("increasing rise bracket and positive target power required")
    G = kernel(m, modes, paired=True)
    profile = G.sum(axis=1)
    rows = []
    result = dict(m=m, modes=modes, watts=watts, rows=rows)
    for rise in rises:
        try:
            row = solve_mean(G, rise, rise*profile/profile.mean())
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row = dict(mean_K=300.+rise, unresolved=str(exc))
        rows.append(row)
    turns = list(crossings(G, rows, "slope_W_K", 0.))
    if not turns or "unresolved" in turns[0]:
        return dict(result, turns=turns, unresolved="no resolved turn in bracket")
    turn = turns[0]
    knots = [rows[0], turn, rows[1]]
    states = ([dict(turn)] if watts == turn["incident_W"] else
              list(crossings(G, knots, "incident_W", watts)))
    for state in states:
        if "unresolved" not in state:
            try:
                state.update(verify(G, watts, state))
            except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
                state.update(fixed_unresolved=str(exc))
    return dict(result, turn=turn, candidates=states)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m", nargs="+", type=int, default=[6, 8, 10, 12, 16])
    parser.add_argument("--modes", nargs="+", type=int, default=[256, 512])
    parser.add_argument("--watts", type=float, default=3.995)
    parser.add_argument("--rises", nargs=2, type=float, default=[17.4, 17.7])
    args = parser.parse_args()
    for m in args.m:
        for modes in args.modes:
            print(json.dumps(study(m, modes, args.watts, args.rises), allow_nan=False), flush=True)
