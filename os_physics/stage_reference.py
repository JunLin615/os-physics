"""Same-assembly comparison of discrete cycle maps and continuous mechanics."""
import argparse
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

from . import project, solid_pulse, stage_continuous, stage_return, stage_stack
from .stage_cycle_response import _repeat


def assemble(job, cycles=1):
    """Project absolute P1 inertia onto all carriage twists and free relative DOFs."""
    return _assemble(job, cycles, None)


def _assemble(job, cycles, operators):
    case = deepcopy(job)
    _, count = _repeat(case, cycles)
    stage, mount = case["stage"], case["mount"]
    motion, stack = stage["motion"], stage["stages"]
    structure, thermal = mount["structure"], mount["thermal"]
    stops = mount.get("stops", [])
    if (set(motion)-{"times_s","velocity_m_s","max_step_s","initial","thermal","power_W"}
            or np.any(stage["travel_m"]) or np.any(motion["velocity_m_s"])
            or any({"rail","gap_z_m"} & pad.keys() for s in stack for pad in s["pads"].values())):
        raise ValueError("continuous reference needs stationary bilateral guides without servos or brakes")
    if (set(mount)-{"structure","links","initial","thermal","stops"} or not isinstance(stops,list)
            or structure["frame"] != stage["frame"] or "bridge" in case
            or any(set(row)-{"loads_N"} for row in case.get("loads") or [])):
        raise ValueError("use one frame, fixed restraints, nodal stops and held forces only")
    ns = len(stack)
    centres = np.array([s["centre_m"] for s in stack])
    carrier = [s["name"] for s in stack].index(case["name"])
    zeros = np.zeros(ns)
    mass, stiffness, force, pads, *_ = stage_stack._position(
        stack, zeros, np.asarray(stage["gravity_m_s2"]), stage["probes"], stage.get("sight"),
        (), None, stage["frame"], zeros, moving=True)
    damping = np.zeros_like(mass)
    for _, _, _, J, k, c in pads:
        stiffness += J.T @ (k[:,None]*J)
        damping += J.T @ (c[:,None]*J)

    x = np.asarray(structure["nodes_m"], float)
    temp = np.asarray(mount.get("initial", {}).get("temperature_K", thermal["initial_K"]))
    if operators is None:
        operators = solid_pulse._model(structure, mount.get("links", ()), x, temp,
                                       thermal["reference_K"], None, temp)
    K,M,C,R = operators[:4]
    free = np.setdiff1d(np.arange(x.size), structure.get("fixed", []))
    B = np.vstack([stage_stack._point(centres, carrier, p) for p in x])
    U = np.column_stack((B, np.eye(x.size)[:,free]))
    inertia = U.T @ M @ U
    inertia[:len(mass),:len(mass)] += mass
    external = np.array([np.ravel(row.get("loads_N", np.zeros_like(x)))
                         for row in case.get("loads") or [{}]*(count*cycles)])
    contact = solid_pulse._Stops(stops, len(x))
    G = np.column_stack((np.zeros((len(stops),len(mass))),contact.B[:,free].toarray()))
    model = dict(mass_kg=((inertia+inertia.T)/2).tolist(),
                 stiffness_N_m=block_diag(stiffness,K[np.ix_(free,free)]).tolist(),
                 damping_Ns_m=block_diag(damping,C[np.ix_(free,free)]).tolist(),
                 force_N=np.column_stack((external@B+force,(external+R)[:,free])).tolist(),
                 normals=G.tolist(), gaps_m=contact.gap.tolist(), stops_N_m=contact.k.tolist(),
                 times_s=motion["times_s"])
    if case.get("auto_impact") is not None:
        model["restitution"] = [case["auto_impact"]["restitution"]]*len(stops)
    fields = []
    for key, pose, relative in [("initial_m","pose_m_rad","relative_m"),
                                ("initial_m_s","velocity_m_rad_s","velocity_m_s")]:
        solid = np.ravel(mount.get("initial", {}).get(relative, np.zeros_like(x)))
        model[key] = np.r_[np.ravel(motion["initial"][pose]),solid[free]].tolist()
        fields.extend(f"stage/{pose}/{i}/{j}" for i in range(ns) for j in range(6))
        fields.extend(f"solid/{relative}/{i//3}/{i%3}" for i in free)
    return dict(frame=stage["frame"], fields=fields, model=model, phases=count)


def solve(*, job, cycles, epsilon, scan_s, scales=None, full_scales=None, audit_s=None):
    """Compare the common mechanical block, preserving both discrete sides."""
    record = assemble(job, cycles)
    discrete = stage_return.solve(job=job, cycles=cycles, epsilon=epsilon, scales=scales,
                                  full_scales=full_scales, event_times=True)
    model = record["model"]
    n = len(model["mass_kg"])
    index = [i for i,key in enumerate(discrete["fields"]) if key in record["fields"]]
    if not index:
        raise ValueError("select mechanical coordinates")
    take = [record["fields"].index(discrete["fields"][i]) for i in index]
    units = np.array(discrete["scales"])[index]
    columns = []
    for j,scale in zip(take,units):
        seed = np.zeros(2*n)
        seed[j] = scale
        result = stage_continuous.solve(**model, scan_s=scan_s, audit_s=audit_s,
            direction=dict(initial_m=seed[:n], initial_m_s=seed[n:]))
        rows = result["samples"][record["phases"]-1::record["phases"]]
        columns.append([np.r_[r["delta_m"],r["delta_m_s"]][take]/units for r in rows])
        if len(columns) == 1:
            events = [dict(time_s=e["time_s"], stop=e["stop"], closing=e["closing"],
                           shifts_s=[]) for e in result["events"]]
        for event, source in zip(events,result["events"],strict=True):
            event["shifts_s"].append(source["shift_s"])
    comparison = []
    for matrix, sample, row in zip(np.stack(columns,-1),discrete["samples"],rows,strict=True):
        nominal = np.r_[row["q_m"],row["v_m_s"]][take]/units
        delta = np.asarray(sample["scaled_state"])[index]-nominal
        errors = {key+"_minus_continuous": (np.asarray(sample[key])[np.ix_(index,index)]-matrix).tolist()
                  for key in ("forward","backward")}
        comparison.append(dict(cycle=sample["cycle"], scaled_transition=matrix.tolist(),
                               scaled_state=nominal.tolist(), state_difference=delta.tolist(), **errors))
    return dict(discrete=discrete, continuous=record, discrete_indices=index,
                events=events, uncertain_windows=result["uncertain_windows"], comparison=comparison)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    print(json.dumps(solve(**project.loads(parser.parse_args().job.read_text())),allow_nan=False))
