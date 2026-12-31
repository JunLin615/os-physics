"""Drive an initially seated solid from a sampled stage motion."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import project, solve, solid_pulse


def build(*, stage, name, mount, loads=None):
    """Return a solid_pulse input with two acceleration holds per stage interval."""
    if {"pivot_m","segments","restart"} & mount.keys():
        raise ValueError("stage provides the pivot and segments of a fresh mount")
    return _drive(stage, name, mount, loads, solve(stage))


def _drive(stage, name, mount, loads, result):
    if mount["structure"]["frame"] != result["frame"]:
        raise ValueError("register stage and mount in one frame")
    i = result["order"].index(name)
    stages = stage["stages"][:i+1]
    axes = np.array([s.get("axis",[0.]*3) for s in stages])
    rows = result["motion"]["samples"]
    if loads is None:
        loads = [{} for _ in rows[1:]]
    if len(loads)!=len(rows)-1 or any(set(r)-{"power_W","loads_N","fixed"} for r in loads):
        raise ValueError("supply only thermal, force or support histories per stage interval")

    def pose(row):
        q = np.array(row["pose_m_rad"][i],float)
        v = np.array(row["velocity_m_rad_s"][i],float)
        q[:3] += row["travel_m"][:i+1]@axes
        v[:3] += row["velocity_m_s"][:i+1]@axes
        return q,v

    x,v = pose(rows[0])
    if "restart" not in mount:
        initial = dict(mount.get("initial") or {})
        if "base_velocity_m_rad_s" in initial:
            raise ValueError("stage supplies the initial base velocity")
        if np.any(v):
            mount = dict(mount, initial=dict(initial, base_velocity_m_rad_s=v.tolist()))
    segments = []
    for left,right,load in zip(rows,rows[1:],loads):
        y,w = pose(right)
        h = (right["time_s"]-left["time_s"])/2
        # Two equal holds preserve both the velocity impulse and its first moment.
        mean = (w-v)/(2*h)
        change = (y-x-h*(v+w))/h**2
        for a in (mean+change,mean-change):
            segments.append(dict(load,dt_s=h,base_m_s2=a[:3].tolist(),angular_rad_s2=a[3:].tolist()))
        x,v = y,w
    return dict(mount,pivot_m=stages[-1]["centre_m"],segments=segments)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    parser.add_argument("--solve",action="store_true")
    args = parser.parse_args()
    case = build(**project.loads(args.job.read_text()))
    print(json.dumps(solid_pulse.solve(**case) if args.solve else case,allow_nan=False))
