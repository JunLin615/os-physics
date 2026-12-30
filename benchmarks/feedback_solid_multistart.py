"""Look for inversion partners with independent temperatures on prism cells."""
import argparse
import json

import numpy as np

from .feedback_solid_box_transfer import solve_starts


def starts(n, count, seed, low, high):
    """Draw once per independent cell and reflect across the insulated edge."""
    grid = np.arange(n*n).reshape(n, n)
    unique, index = np.unique(np.minimum(grid, grid[::-1, ::-1].T).ravel(), return_inverse=True)
    rng = np.random.Generator(np.random.PCG64(seed))
    for _ in range(count):
        T = rng.uniform(low, high, len(unique))[index].reshape(n, n)
        yield T
        yield T[::-1, ::-1]


def study(m, modes=256, watts=3.95, count=32, seed=27, low=315., high=329.):
    if not 300 <= low < high <= 360 or count < 1:
        raise ValueError("need paired starts in the synthetic temperature range")
    result = solve_starts(m, modes, watts, starts(2*m, count, seed, low, high))
    result.update(watts=watts, pairs=count, seed=seed, low_K=low, high_K=high)
    states = result["candidates"]
    for k, state in enumerate(states):
        T = np.array(state["temperature_K"]).reshape(2*m, 2*m)
        state["x_reflection_K"] = float(abs(T-T[::-1]).max())
        state["hits"] = sum(r.get("candidate") == k for r in result["trials"])
        state["inversion_matches"] = [
            j for j, other in enumerate(states)
            if abs(T.ravel()[::-1]-other["temperature_K"]).max() <= result["separation_K"]]
    for a, b in zip(result["trials"][::2], result["trials"][1::2], strict=True):
        if "candidate" in a and "candidate" in b:
            T = np.array(states[a["candidate"]]["temperature_K"])
            U = np.array(states[b["candidate"]]["temperature_K"])
            a["paired_field_difference_K"] = float(abs(T[::-1]-U).max())
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--m", type=int, nargs="+", default=[2, 4, 8])
    p.add_argument("--modes", type=int, default=256)
    p.add_argument("--watts", type=float, default=3.95)
    p.add_argument("--count", type=int, default=32)
    p.add_argument("--seed", type=int, default=27)
    p.add_argument("--low", type=float, default=315.)
    p.add_argument("--high", type=float, default=329.)
    args = vars(p.parse_args())
    for m in args.pop("m"):
        print(json.dumps(study(m, **args), allow_nan=False), flush=True)
