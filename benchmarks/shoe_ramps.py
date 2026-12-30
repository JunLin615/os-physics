"""Iterate piecewise linear nodal friction power, preserving jumps and event times."""
import argparse
import json

import numpy as np

from .shoe_branches import model
from .shoe_face_rates import integrate
from .shoe_recouple import return_map
from .shoe_stroke_history import compare as strokes
from .shoe_tree import FAILURES


def difference(first, second):
    """Exact integral of absolute differences, splitting at knots and zero crossings."""
    def values(parts, edges):
        ts = np.r_[0., [p["end_s"] for p in parts]]
        if ts[-1] != edges[-1] or min(np.diff(ts)) <= 0:
            raise ValueError("ordered ramps must span the same duration")
        i = np.searchsorted(ts[1:], edges[:-1], side="right")
        u = (np.stack([edges[:-1], edges[1:]])-ts[i])/(ts[i+1]-ts[i])
        left = np.array([p["start_W"] for p in parts])[i]
        right = np.array([p["end_W"] for p in parts])[i]
        return left+(right-left)*u[..., None]

    grid = np.unique([0.]+[p["end_s"] for p in first+second])
    a, b = values(first, grid)-values(second, grid)
    total = abs(a)+abs(b)
    cross = np.sign(a)*np.sign(b) < 0
    total[cross] = (a[cross]**2+b[cross]**2)/total[cross]
    return float(np.diff(grid)@total.sum(axis=1)/2)


def follow(start, baths, evaluate, settings, n, tolerance_J, limit, average, samples=None):
    rows = []
    result = dict(average=average, status="unresolved", iterations=rows)
    zero = np.zeros_like(start).tolist()
    ts = .00125*(np.arange(n*len(baths)+1)/n)
    source = [[dict(end_s=float(dt), start_W=zero, end_W=zero)] for dt in np.diff(ts)]
    try:
        for _ in range(limit):
            states = [start]
            row = dict(states_K=states, deposited_J=0.)
            rows.append(row)
            if samples is not None:
                row["samples_K"] = []
            current = start
            for i, parts in enumerate(source):
                t = 0.
                if samples is not None:
                    grid = np.linspace(0., parts[-1]["end_s"], samples+1)[1:]
                for part in parts:
                    dt = part["end_s"]-t
                    a, b = part["start_W"], part["end_W"]
                    dense = []
                    step, = integrate(current, observe=dense.append if samples is not None else None,
                                      heater_W=a, heater_end_W=b,
                                      baths_K=(baths[i//n],), hold_s=dt,
                                      max_step_s=.00125/8, **settings)
                    if samples is not None:
                        points = grid[(grid > t) & (grid <= part["end_s"])]
                        if len(points):
                            row["samples_K"].extend((300+dense[0](points-t)[:-1].T).tolist())
                    current = step["end_K"]
                    row["deposited_J"] += (sum(a)+sum(b))*dt/2
                    t = part["end_s"]
                states.append(current)
            loss = evaluate(states)
            row["loss"] = loss
            if "unresolved" in loss:
                result["unresolved"] = loss["unresolved"]
                return result
            target = []
            for h, dt in zip(loss["steps"], np.diff(ts)):
                if average:
                    power = (np.array(h["nodal_J"])/dt).tolist()
                    target.append([dict(end_s=float(dt), start_W=power, end_W=power)])
                else:
                    target.append(h["intervals"])
            row["residual_l1_J"] = sum(difference(a, b) for a, b in zip(source, target))
            if row["residual_l1_J"] <= tolerance_J:
                result["status"] = "within_source_tolerance"
                return result
            source = target
    except FAILURES as exc:
        result["unresolved"] = str(exc)
        return result
    result["unresolved"] = "iteration limit"
    return result


def compare(divisions=1, level=2, n=1, drive_N_m=1e7, event_limit=1000, tolerance_J=1e-14,
            limit=5, method="DOP853"):
    if (not 0 < drive_N_m < np.inf or not 0 < tolerance_J < np.inf
            or type(limit) is not int or limit < 1
            or type(event_limit) is not int or event_limit < 1):
        raise ValueError("positive stiffness, heat tolerance and iteration budget required")
    prep = strokes(divisions, .5, levels=[], samples=[n], method=method)
    if "unresolved" in prep:
        return prep
    start = prep["preparation"]["end_K"]
    baths = [h["bath_K"] for h in prep["holds"]]
    structure = model(1, 0., divisions=divisions)["structure"]
    evaluate = return_map(structure, level, n, 3e-7, drive_N_m, event_limit, ramps=True)
    settings = dict(divisions=divisions, consistent_fraction=.5, method=method, rtol=1e-10)
    runs = [follow(start, baths, evaluate, settings, n, tolerance_J, limit, avg)
            for avg in (True, False)]
    return dict(baths_K=baths, runs=runs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=1)
    parser.add_argument("--level", type=int, default=2)
    parser.add_argument("--n", type=int, default=1)
    parser.add_argument("--method", choices=["DOP853", "Radau"], default="DOP853")
    args = vars(parser.parse_args())
    print(json.dumps(dict(settings=args, **compare(**args)), allow_nan=False))
