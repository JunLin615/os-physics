"""Recompute the entire pressure and slip history after returning friction heat."""
import argparse
import json

import numpy as np

from os_physics import solid
from .shoe_branches import model
from .shoe_drive_rates import segment
from .shoe_partition import correct
from .shoe_stroke_history import centroids, compare as strokes, history, projection
from .shoe_tree import FAILURES


def event_history(p, area, command, times, drive_N_m, deposit, event_limit, ramps=False):
    """Keep event mechanics inside each thermal interval, returning integrated heat."""
    shear = None
    rows = []
    for i, (dx, dt) in enumerate(zip(np.diff(command), np.diff(times))):
        row = segment(p[i:i+2], area, dx, dt, drive_N_m,
                      initial_Pa=shear, limit=event_limit, detail=ramps)
        rows.append(row)
        if ramps:
            for part in row["intervals"]:
                part.pop("patch_J")
                for key in ("start_W", "end_W"):
                    part[key] = deposit(np.array(part[key])).tolist()
        if "unresolved" in row:
            return dict(steps=rows, unresolved=row["unresolved"])
        shear = np.array(row.pop("shear_Pa"))
        row["nodal_J"] = deposit(np.array(row.pop("patch_J"))).tolist()
        row["reaction_N"] = float(-area@shear)
        row["position_m"] = float(command[i+1]+row["reaction_N"]/drive_N_m)
        row["end_s"] = float(times[i+1])
    return dict(steps=rows, dissipated_J=sum(r["dissipated_J"] for r in rows),
                max_abs_residual_J=max(abs(r["residual_J"]) for r in rows))


def return_map(structure, level, n, travel_m, drive_N_m=None, event_limit=None, ramps=False):
    """From corrected nodal temperatures to the next full distribution of losses."""
    xyz = np.array(structure["nodes_m"])
    stop, = structure["stops"]
    faces = np.array(stop["faces"])
    deposit = projection(len(xyz), faces, level)

    def evaluate(states):
        pressures = []
        for t in states:
            solid_state = solid.solve(**structure, delta_K=np.array(t)-300)
            ux = np.array(solid_state["displacement_m"])[:, 0]
            pressures.append(stop["stiffness_N_m3"]*(ux-stop["gap_m"]))
        p, area = centroids(xyz, faces, np.array(pressures), level)
        u = np.arange(len(states))/n
        command = travel_m*(1-abs(u%2-1))
        if event_limit is not None:
            return event_history(p, area, command, .00125*u, drive_N_m, deposit, event_limit, ramps)
        return history(p, area, command, .00125*u, deposit=deposit,
                       drive_N_m=drive_N_m)

    return evaluate


def iterate(start, baths, estimate, evaluate, settings, n, share, seed, tolerance_J, limit):
    """Test the returned heat vector, including every node and time interval."""
    rows = []
    result = dict(seed_scale=seed, iterations=rows, status="unresolved")
    source = seed*share*np.array([s["nodal_J"] for s in estimate["steps"]])
    for _ in range(limit):
        rule = dict(steps=[dict(nodal_J=v.tolist()) for v in source])
        row = correct(start, baths, rule, 1., n, settings)
        row["share"] = share  # Candidate source already includes the partition.
        rows.append(row)
        if "unresolved" in row:
            return result
        try:
            loss = evaluate([start]+[h["end_K"] for h in row["steps"]])
        except FAILURES as exc:
            row["unresolved"] = str(exc)
            return result
        if "unresolved" in loss:
            row.update(loss=loss, unresolved=loss["unresolved"])
            return result
        target = share*np.array([s["nodal_J"] for s in loss["steps"]])
        residual = float(abs(target-source).sum())
        row.update(loss=loss, source_J=source.tolist(), residual_l1_J=residual)
        if residual <= tolerance_J:
            result["status"] = "within_source_tolerance"
            break
        source = target
    else:
        result["unresolved"] = "iteration limit"
    return result


def compare(divisions=2, fraction=.5, level=4, n=2, travel_m=3e-7, share=1.,
            seeds=(0., 1., 4.), tolerance_J=1e-14, limit=5, method="DOP853", drive_N_m=None,
            event_limit=None):
    if (not 0 <= share <= 1 or not 0 < tolerance_J < np.inf
            or type(limit) is not int or limit < 1 or not seeds
            or not all(0 <= seed < np.inf for seed in seeds)):
        raise ValueError("check partition, tolerance, iteration limit and nonnegative seeds")
    if drive_N_m is not None and not 0 < drive_N_m < np.inf:
        raise ValueError("positive finite drive stiffness required")
    if event_limit is not None and (drive_N_m is None or type(event_limit) is not int or event_limit < 1):
        raise ValueError("event integration needs a series drive and positive interval budget")
    result = strokes(divisions, fraction, levels=[level], samples=[n], travel_m=travel_m,
                     method=method, nodal=True)
    if "unresolved" in result:
        return result
    trial, = result["trials"]
    if "unresolved" in trial:
        return result
    estimate, = trial["rules"]
    if "unresolved" in estimate:
        return result
    settings = dict(divisions=divisions, consistent_fraction=fraction, method=method, rtol=1e-10)
    start = result["preparation"]["end_K"]
    baths = [h["bath_K"] for h in result["holds"]]
    evaluate = return_map(model(1, 0., divisions=divisions)["structure"], level, n, travel_m,
                          drive_N_m, event_limit)
    result["runs"] = [iterate(start, baths, estimate, evaluate, settings, n, share,
                              seed, tolerance_J, limit) for seed in seeds]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=2)
    parser.add_argument("--fraction", type=float, default=.5)
    parser.add_argument("--level", type=int, default=4)
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--travel-m", type=float, default=3e-7)
    parser.add_argument("--drive-N-m", type=float, help="series spring stiffness (N/m)")
    parser.add_argument("--event-limit", type=int, help="resolve events up to this many pieces per step")
    parser.add_argument("--share", type=float, default=1.)
    parser.add_argument("--seeds", type=float, nargs="+", default=[0., 1., 4.])
    parser.add_argument("--tolerance-J", type=float, default=1e-14)
    parser.add_argument("--limit", type=int, default=5)
    parser.add_argument("--method", choices=["DOP853", "Radau"], default="DOP853")
    args = vars(parser.parse_args())
    print(json.dumps(dict(settings=args, **compare(**args)), allow_nan=False))
