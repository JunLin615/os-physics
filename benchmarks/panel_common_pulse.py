"""Find one ten-reading counterexample shared by two calibrated heat discretizations."""
import argparse
from fractions import Fraction as F
from itertools import combinations
import json
import math

import numpy as np
from scipy.optimize import linprog

from os_physics.panel_partition import _range


def columns(row, idx):
    for x, y, z in zip(row["step_K"], row["delayed_K"][idx], row["delayed_K"][-1], strict=True):
        yield F(x)-F(y), F(y)-F(z)


def common(records, jump=.01):
    left, right = records
    if any("pulse" not in d for d in records):
        return dict(unresolved="check calibration and pulse failures")
    for key in ("observations_K", "allowance_K", "clock_s", "timestamp_s", "jitter_s"):
        if left[key] != right[key]:
            raise ValueError("different observations or clock settings")
    p = left["pulse"]
    for key in ("cap", "relative", "allowance_K", "times_s", "jump_s", "lag_drift_s"):
        if p[key] != right["pulse"][key]:
            raise ValueError("different follow-up settings")
    if not (0 <= p["relative"] < 1 and p["cap"] >= 0 and p["allowance_K"] >= 0
            and 0 <= left["jitter_s"] <= .00005 and 0 <= p["lag_drift_s"] <= .00001):
        raise ValueError("check allowances and drift")
    times = p["times_s"]
    rel, cap = F(p["relative"]), F(p["cap"])
    intervals = [(1-rel, 1+rel)]*4
    matrices, selected = [], []
    for i, sign in enumerate((1, -1)):
        f, g = left["fits"][i], right["fits"][i]
        if any(f[key] != g[key] for key in ("lag_s", "wire_J_K", "depth_contrast")):
            raise ValueError("different contact or readout hypotheses")
        tau = f["lag_s"]+sign*p["lag_drift_s"]
        cutoff = left["timestamp_s"]+sign*left["jitter_s"]
        if abs(F(cutoff)-F(left["timestamp_s"])) > F(left["clock_s"]):
            return dict(unresolved="timestamp outside clock allowance")
        selected.append(dict(lag_s=tau, cutoff_s=cutoff, jump_s=jump))
        rows = [next(r for r in d["pulse"]["endpoints"][i]
                     if r["lag_s"] == tau and r["off_s"] == cutoff) for d in records]
        lo = max(r["bias_K"][0] for r in rows)
        hi = min(r["bias_K"][1] for r in rows)
        low, high = F(math.nextafter(lo, math.inf)), F(math.nextafter(hi, -math.inf))
        if low > high:
            return dict(unresolved="no common interior bias")
        intervals.append((low, high))
        for row in rows:
            matrix = []
            for (a, b), _ in zip(columns(row, p["jump_s"][i].index(jump)), times, strict=True):
                v = [F(0)]*6
                v[2*i:2*i+2], v[4+i] = [a, b], F(1)
                matrix.append(v)
            matrices.append(matrix)
    # Minimize the greatest width of the four predictions at any time.
    constraints = []
    for x, y in combinations(np.array(matrices, dtype=float), 2):
        constraints.extend([x-y, y-x])
    a = np.vstack(constraints)
    limits = np.array([[1, -1, 0, 0, 0, 0, 0], [0, 0, 1, -1, 0, 0, 0]])
    bounds = [(float(l), float(h)) for l, h in intervals]+[(0., None)]
    lp = linprog([0.]*6+[1.], np.vstack([np.c_[a, -np.ones(len(a))], limits, -limits]),
                 np.r_[np.zeros(len(a)), np.full(4, float(cap))], bounds=bounds)
    if not lp.success:
        return dict(unresolved=lp.message)
    # Clip numerical roundoff in the candidate and verify the actual result.
    values = [max(l, min(h, F(t))) for (l, h), t in zip(intervals, lp.x[:-1], strict=True)]
    for i in (0, 2):
        values[i+1] = max(values[i]-cap, min(values[i]+cap, values[i+1]))
    predictions = [[sum(a*b for a, b in zip(v, values, strict=True)) for v in m] for m in matrices]
    pairs = [(min(r), max(r)) for r in zip(*predictions, strict=True)]
    reserve = F(p["allowance_K"])-max(h-l for l, h in pairs)/2
    result = dict(selected=selected, reserve_K=_range([reserve]))
    if reserve < 0:
        return dict(result, unresolved="no verified common reading")
    return dict(result, gains=list(map(str, values[:4])), bias_K=list(map(str, values[4:])),
                common_K=[str((l+h)/2) for l, h in pairs],
                uniform_step_radius_K=_range([reserve/(2*max(values[:4]))]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs=2, help="two panel_contact_clock results")
    parser.add_argument("--jump", type=float, default=.01)
    args = parser.parse_args()
    records = []
    for path in args.files:
        with open(path, encoding="utf8") as stream:
            records.append(json.load(stream))
    print(json.dumps(common(records, args.jump), allow_nan=False))
