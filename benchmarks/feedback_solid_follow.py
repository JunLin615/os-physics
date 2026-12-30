"""Reproject a fixed square while re-solving each candidate thermal branch."""
import argparse
import json

import numpy as np

from .feedback_solid_branches import attempts, setup


def follow(n, depth, order, watts, seed, iterations=6):
    if type(iterations) is not int or iterations < 1:
        raise ValueError("positive iteration budget required")
    trace = []
    row = dict(n=n, depth=depth, order=order, incident_W=watts, seed_K=seed, trace=trace)
    u = None
    previous = None
    try:
        for _ in range(iterations):
            system = setup(n, depth, order, u)
            start = seed if previous is None else previous.tolist()
            state, = attempts(system, watts, [start], fields=True)
            state.pop("seed_K")
            trace.append(state)
            if "growth_per_s" in state:
                state["frozen_growth_per_s"] = state.pop("growth_per_s")
            if "unresolved" in state:
                return dict(row, unresolved=state["unresolved"])
            new = np.array(state.pop("displacement_m"))
            temperature = np.array(state.pop("temperature_K"))
            if previous is not None:
                state.update(change_m=float(abs(new-u).max()),
                             change_K=float(abs(temperature-previous).max()))
                if state["change_m"] < 1e-14 and state["change_K"] < 1e-8:
                    return dict(row, temperature_K=temperature.tolist(), displacement_m=new.tolist())
            previous, u = temperature, new
    except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
        return dict(row, unresolved=str(exc))
    return dict(row, unresolved="geometry iteration budget")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=4)
    p.add_argument("--depth", type=int, default=2)
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--watts", type=float, default=4.)
    p.add_argument("--seeds", type=float, nargs="+", default=[301., 307., 311., 313.])
    args = vars(p.parse_args())
    for seed in args.pop("seeds"):
        print(json.dumps(follow(**args, seed=seed), allow_nan=False), flush=True)
