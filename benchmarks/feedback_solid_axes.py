"""Cross lateral, depth and temporal refinement on identical physical times."""
import argparse
from itertools import product
import json

import numpy as np

from .feedback_solid_shared_start import study


def contrasts(runs, path):
    """Each digit indexes lateral, depth, time. Zero denotes a fixed coarse axis."""
    traces = {}
    unresolved = {}
    for key, run in runs.items():
        row = run if "unresolved" in run else run["paths"][path]
        if "unresolved" in row:
            unresolved[key] = row["unresolved"]
            continue
        times = row["times_s"]
        if (len(times) != 4*run["blocks"]+1 or len(times) != len(row["midpoint_K"])
                or times[0] != 0 or times[-1] != run["duration_s"]
                or any(a >= b for a, b in zip(times, times[1:]))):
            unresolved[key] = "incomplete or non-increasing accepted clock"
            continue
        traces[key] = dict(zip(times, row["midpoint_K"]))
    results = {}
    for pattern in map("".join, product("01-", repeat=3)):
        if "-" not in pattern:
            continue
        keys = list(map("".join, product(*("01" if x == "-" else x for x in pattern))))
        missing = [k for k in keys if k not in traces]
        if missing:
            results[pattern] = dict(unresolved_runs=missing)
            continue
        times = sorted(set.intersection(*(set(traces[k]) for k in keys)))
        if len(times) != min(len(traces[k]) for k in keys):
            results[pattern] = dict(unresolved="accepted clocks do not nest")
            continue
        values = np.array([[traces[k][t] for t in times] for k in keys])
        while len(values) > 1:
            values = values[1::2]-values[::2]
        delta = values[0]
        peak = int(abs(delta).argmax())
        results[pattern] = dict(times_s=times, change_K=delta.tolist(),
                                peak_s=times[peak], signed_peak_K=float(delta[peak]))
    return dict(unresolved=unresolved, contrasts=results)


def grid(n=2, depth=1, blocks=8, **options):
    runs = {}
    for i, j, k in product(range(2), repeat=3):
        params = dict(n=n*2**i, depth=depth*2**j, blocks=blocks*2**k)
        try:
            row = study(**params, levels=0, **options)
        except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
            row = dict(params, unresolved=str(exc))
        runs[f"{i}{j}{k}"] = row
    return dict(runs=runs, paths=[contrasts(runs, path) for path in range(2)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key, default in (("n", 2), ("depth", 1), ("blocks", 8), ("order", 2)):
        parser.add_argument("--"+key, type=int, default=default)
    print(json.dumps(grid(**vars(parser.parse_args())), allow_nan=False))
