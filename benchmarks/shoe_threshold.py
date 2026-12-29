"""Gap at a given mean contact duration on a fixed rectangular footprint."""
import json

import numpy as np
from scipy.optimize import brentq

from os_physics import solve
from .shoe_window import request


def crossing(shape=(2,2,1), bounds_um=(4.9,5.6), target_s=.25, steps=4, window=(.25,.75)):
    lo, hi = bounds_um
    if (not 0 <= lo < hi < np.inf or not 0 <= window[0] < window[1] <= 1
            or not 0 < target_s < window[1]-window[0] or type(steps) is not int or steps < 1):
        raise ValueError("check gap bracket, sampling intervals, window and interior target")
    trials = []
    row = dict(shape=shape, bounds_um=bounds_um, target_s=target_s,
               intervals_per_bath=steps, window_s=window, trials=trials)
    cache = {}

    def residual(gap):
        if gap not in cache:
            trial = dict(gap_um=gap)
            trials.append(trial)
            r = solve(request(shape, steps, window, gap))
            if r["b"]["uncovered_faces"]:
                raise RuntimeError("incomplete observation footprint")
            trial.update(r["area_history"])
            cache[gap] = trial["mean_duration_s"]-target_s
        return cache[gap]

    try:
        if residual(lo)*residual(hi) > 0:
            return dict(row, unresolved="no duration bracket")
        root = brentq(residual, lo, hi, xtol=1e-9)
        if abs(residual(root)) > 1e-7:
            return dict(row, unresolved="duration residual or branch jump")
        return dict(row, crossing_um=root, residual_s=residual(root))
    except (ValueError, RuntimeError) as exc:
        return dict(row, unresolved=str(exc))


if __name__ == "__main__":
    for shape in ((2,2,1), (4,2,2), (4,4,2)):
        for n in (4,16):
            print(json.dumps(crossing(shape, steps=n), allow_nan=False), flush=True)
