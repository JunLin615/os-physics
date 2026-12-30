"""Tilted hot shoe withdrawal with sampled or clipped contact heat feedback."""
import argparse
import json

import numpy as np

from os_physics.surface_contact import solve
from .shoe_solid import case


def compare(divisions=2, level=0, n=4, returns=1, tilt_rad=-5e-5, limit_m=2e-6, clip_normal=False):
    data = case(divisions, level, n)
    data["steps"] = data["steps"][:2*n+1]
    data["thermal"]["times_s"] = data["thermal"]["times_s"][:2*n+2]
    for s in data["steps"]:
        s["rotation_rad"] = [[0., 0., tilt_rad]]
    rows, histories = [], []
    for clip in (False, True):
        row = dict(clip_heat=clip)
        rows.append(row)
        try:
            result = solve(**data, clip_heat=clip, clip_normal=clip_normal,
                           slip_substeps=returns, pair_limit_m=[limit_m])
        except RuntimeError as exc:
            row.update(unresolved=str(exc))
            continue
        h = result["history"]
        a, b = [s["resultants"][0] for s in (h[n], h[-1])]
        if b["pair_audit"]["exceeded"]:
            row.update(unresolved="material pair limit exceeded")
        else:
            histories.append(h)
        row.update(withdrawal_J=b["cumulative_slip_work_J"]-a["cumulative_slip_work_J"],
                   max_normal_error_N=max(abs(s["resultants"][0]["normal_error_N"][0]) for s in h[n:]),
                   initial_closed_m2=a["closed_m2"], final_closed_m2=b["closed_m2"],
                   max_imbalance_J=max(abs(s["imbalance_J"]) for s in h),
                   conductance_W_K=[sum(s["conductance_W_K"]) for s in h[n:]])
    out = dict(divisions=divisions, level=level, n=n, returns=returns, tilt_rad=tilt_rad,
               limit_m=limit_m, clip_normal=clip_normal, cases=rows)
    if len(histories) == 2:
        for key in ("temperature_K", "pressure_Pa"):
            delta = np.array([[s[key] for s in h[n:]] for h in histories])
            out["max_abs_delta_"+key] = float(abs(delta[1]-delta[0]).max())
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=2)
    parser.add_argument("--levels", type=int, nargs="+", default=[0, 1])
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--returns", type=int, default=1)
    parser.add_argument("--tilt-rad", type=float, default=-5e-5)
    parser.add_argument("--limit-m", type=float, default=2e-6)
    parser.add_argument("--clip-normal", action="store_true")
    args = vars(parser.parse_args())
    for level in args.pop("levels"):
        print(json.dumps(compare(level=level, **args), allow_nan=False))
