"""First thermal correction from independently integrated sliding losses."""
import argparse
import json
from math import fsum

import numpy as np

from .shoe_face_rates import integrate
from .shoe_stroke_history import compare as strokes
from .shoe_tolerance import hot_time
from .shoe_tree import FAILURES


def correct(start_K, baths, rule, share, n, settings, observe=None):
    """Hold projected power constant within a pressure interval."""
    rows = []
    result = dict(share=share, steps=rows)
    current = start_K
    dt = .00125/n
    try:
        for i, step in enumerate(rule["steps"]):
            dense = []
            source = share*np.array(step["nodal_J"])/dt
            row, = integrate(current, heater_W=source, baths_K=(baths[i//n],),
                             hold_s=dt, max_step_s=.00125/8, observe=dense.append, **settings)
            if observe is not None:
                observe(dense[0], source, row["bath_K"])
            current = row["end_K"]
            rows.append(row)
            row["deposited_J"] = float(source.sum()*dt)
            try:
                row["hot"] = hot_time(dense[0], 7 if settings["method"] == "DOP853" else 3, 24)
            except FAILURES as exc:
                row["hot_unresolved"] = str(exc)
    except FAILURES as exc:
        result["unresolved"] = str(exc)
        return result
    result.update(end_K=current, deposited_J=fsum(h["deposited_J"] for h in rows),
                  bath_J=fsum(h["cumulative_inward_J"] for h in rows))
    if all("hot" in h for h in rows):
        result["hot_s"] = [fsum(h["hot"]["duration_s"][j] for h in rows) for j in (0, 1)]
    return result


def compare(divisions=2, fraction=.5, level=4, samples=(1, 4), shares=(.5, 1.),
            capacity=1e6, method="DOP853", rtol=1e-10, audit=None):
    if not all(0 <= share <= 1 for share in shares):
        raise ValueError("deposition fractions must be in [0,1]")
    result = strokes(divisions, fraction, levels=[level], samples=samples,
                     capacity=capacity, method=method, nodal=True)
    settings = dict(divisions=divisions, consistent_fraction=fraction,
                    volumetric_J_m3K=capacity, method=method, rtol=rtol)
    baths = [h["bath_K"] for h in result["holds"]]
    for trial in result["trials"]:
        if "unresolved" in trial:
            continue
        rule, = trial["rules"]
        if "unresolved" in rule:
            continue
        trial["projection_error_J"] = fsum(fsum(h["nodal_J"]) for h in rule["steps"])-rule["dissipated_J"]
        runs = trial["corrections"] = []
        for share in (0., *shares):
            paths = []
            def observe(path, source, bath):
                paths.append((path, source, bath))

            run = correct(result["preparation"]["end_K"], baths, rule, share,
                          trial["samples_per_hold"], settings, observe if audit else None)
            if audit and "end_K" in run:
                try:
                    run["audit"] = audit(paths)
                except FAILURES as exc:
                    run["audit_unresolved"] = str(exc)
            runs.append(run)
            base = runs[0]
            if "end_K" in base and "end_K" in run:
                delta = np.array(run["end_K"])-base["end_K"]
                run["delta_end_range_K"] = [float(delta.min()), float(delta.max())]
                run["delta_bath_J"] = run["bath_J"]-base["bath_J"]
            if "hot_s" in base and "hot_s" in run:
                run["delta_hot_s"] = [run["hot_s"][j]-base["hot_s"][1-j] for j in (0, 1)]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=2)
    parser.add_argument("--fraction", type=float, default=.5)
    parser.add_argument("--capacity", type=float, default=1e6)
    parser.add_argument("--level", type=int, default=4)
    parser.add_argument("--samples", type=int, nargs="+", default=[1, 4])
    parser.add_argument("--shares", type=float, nargs="+", default=[.5, 1.])
    parser.add_argument("--method", choices=["DOP853", "Radau"], default="DOP853")
    parser.add_argument("--rtol", type=float, default=1e-10)
    args = vars(parser.parse_args())
    print(json.dumps(dict(settings=args, **compare(**args)), allow_nan=False))
