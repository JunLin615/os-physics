"""Follow warm backward-Euler candidates as the capacity matrix changes."""
import argparse
import json

import numpy as np
from scipy.optimize import root

from .shoe_face import equations, study
from .shoe_face_mesh import hot_area
from .shoe_tree import FAILURES


def follow(initial_K, steps=8, reverse=False):
    if type(steps) is not int or steps < 1:
        raise ValueError("need positive integer continuation steps")
    rise = np.asarray(initial_K, float)-300
    if rise.shape != (8,) or not np.all(np.isfinite(rise) & (rise > -300)):
        raise ValueError("need eight positive temperatures")
    fractions = np.linspace(0.,1.,steps+1)
    if reverse:
        fractions = fractions[::-1]
    rows = []
    for fraction in fractions:
        row = dict(consistent_fraction=float(fraction))
        rows.append(row)
        try:
            step = equations(consistent_fraction=fraction)
            result = root(lambda t: step(t,2.5)[0], rise, tol=1e-11)
            residual, power, area = step(result.x,2.5)
            row.update(candidate_K=(300+result.x).tolist(), area_m2=area,
                       above_bath_K=max(0., max(result.x)-20),
                       above_bath_m2=hot_area(result.x,1),
                       residual_J=float(max(abs(residual))), inward_W=float(power.sum()),
                       change_K=float(max(abs(result.x-rise))))
            if not result.success or not row["residual_J"] < 1e-9:
                raise RuntimeError(result.message if not result.success else "large residual")
            if min(result.x) <= -300:
                raise ValueError("nonpositive temperature")
            row["end_K"] = row.pop("candidate_K")
            rise = result.x
        except FAILURES as exc:
            row["unresolved"] = str(exc)
            break
    return rows


def bridge(low_K, high_K, steps=16):
    """Prescribe node 3 temperature, solving for the other seven and the fraction."""
    if type(steps) is not int or steps < 1:
        raise ValueError("need positive integer bridge steps")
    low, high = np.asarray(low_K, float)-300, np.asarray(high_K, float)-300
    if (low.shape != (8,) or high.shape != (8,) or not np.isfinite([low, high]).all()
            or not low[3] < high[3] or min(low.min(), high.min()) <= -300):
        raise ValueError("need positive eight-node states ordered by node 3 temperature")
    lumped = equations()
    consistent = equations(consistent_fraction=1.)
    seed = np.r_[np.delete(low,3), 0.]
    rows = []
    for t in np.linspace(low[3], high[3], steps+1):
        def residual(x):
            rise = np.insert(x[:-1], 3, t)
            a = lumped(rise, 2.5)[0]
            b = consistent(rise, 2.5)[0]
            return a+x[-1]*(b-a)

        row = dict(node3_K=t+300)
        rows.append(row)
        try:
            result = root(residual, seed, tol=1e-11)
            rise = np.insert(result.x[:-1], 3, t)
            f = float(result.x[-1])
            row.update(consistent_fraction=f, candidate_K=(300+rise).tolist(),
                       residual_J=float(max(abs(residual(result.x)))))
            if not result.success or not row["residual_J"] < 1e-9:
                raise RuntimeError(result.message if not result.success else "large residual")
            if not -1e-10 <= f <= 1+1e-10 or min(rise) <= -300:
                raise ValueError("outside the mixture or temperature range")
            row.update(area_m2=lumped(rise,2.5)[2], above_bath_K=max(0., max(rise)-20))
            row["end_K"] = row.pop("candidate_K")
            seed = result.x
        except FAILURES as exc:
            row["unresolved"] = str(exc)
            break
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=8)
    args = parser.parse_args()
    trials = study()["trials"]
    for i, trial in enumerate(trials):
        row = dict(index=i, initial=trial)
        if "end_K" in trial:
            path = row["forward"] = follow(trial["end_K"], args.steps)
            if "end_K" in path[-1]:
                row["reverse"] = follow(path[-1]["end_K"], args.steps, True)
        print(json.dumps(row, allow_nan=False), flush=True)

    if all("end_K" in t for t in trials[1:]):
        path = bridge(trials[1]["end_K"], trials[2]["end_K"], args.steps)
        print(json.dumps(dict(bridge=path), allow_nan=False))
