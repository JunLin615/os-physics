"""Finite directional responses over repeated stage and solid commands."""
import argparse
from copy import deepcopy
import json
from pathlib import Path

import numpy as np

from scipy.interpolate import CubicHermiteSpline

from . import project, stage_reaction, solid_pulse
from .stage_cycles import _events, _read


def _repeat(case, cycles):
    motion = case["stage"]["motion"]
    times = motion["times_s"]
    period = times[-1]
    if times[0] != 0 or not period > 0:
        raise ValueError("start a positive period at zero")
    if "controller" in motion:
        tick = motion["controller"]["period_s"]
        if not tick > 0 or abs(round(period/tick)*tick-period) > 4*np.spacing(period):
            raise ValueError("span whole controller ticks")
    motion["times_s"] = [0.] + [
        k*period+t if t < period else (k+1)*period
        for k in range(cycles) for t in times[1:]]
    commands = [(case["stage"], "travel_m"), (motion, "velocity_m_s")]
    commands.extend((spec, "command") for spec in motion.get("pad_brakes", {}).values())
    for owner,key in commands:
        data = owner[key]
        if len(data) != len(times) or not np.array_equal(data[0],data[-1]):
            raise ValueError("close travel, velocity and brake command tables")
        owner[key] = list(data[:1]) + list(data[1:])*cycles
    if case.get("loads") is not None:
        case["loads"] = list(case["loads"])*cycles
    return motion["times_s"][1:], len(times)-1


def _case(job, cycles, direction, scale):
    case = deepcopy(job)
    for path, value in direction.items():
        keys = path.split("/")
        if keys[0] not in {"stage","mount","loads","bridge"} or keys[:3] == ["stage","motion","times_s"]:
            raise ValueError("perturb physical inputs on the same command clock")
        owner = case
        for name in keys[:-1]:
            owner = owner[int(name)] if isinstance(owner,list) else owner[name]
        key = int(keys[-1]) if isinstance(owner,list) else keys[-1]
        if type(owner[key]) not in (float,int) or not np.isfinite(value):
            raise ValueError("use numeric scalar directions")
        owner[key] += scale * value
    ends, count = _repeat(case,cycles)
    return case, ends, count


def _contact(step):
    stops = step.get("stops",{})
    changed = tuple(stops.get("changed",()))
    gaps = stops.get("gap_m")
    topology = tuple(stops.get(k,[]) for k in ("entered_pairs","departed_pairs","transient_pairs"))
    if isinstance(gaps,list) and all(type(k) is int and 0<=k<len(gaps) for k in changed):
        branch = tuple(gaps[k]<0 for k in changed)
    else:
        branch = None
    return changed, branch, topology


def _core_branch(face):
    axial = face.get("axial", {})
    if "cores" in axial:
        return tuple(tension > 0 for tension in axial["tension_N"])


def _partners(geometry):
    return tuple(zip(geometry["patch"],geometry["source"],geometry["target"]))


def _memory(mount):
    return bool({"source_shear_Pa","shear_tangent_Pa"} & (mount.get("initial") or {}).keys())


def _switch(step, memory):
    contact = _contact(step)
    if "target" in step.get("stops", {}) and "geometry" not in step["stops"]:
        contact += (step["entry_stops"]["target"], step["stops"]["target"],
                    step["stops"]["interval_state"])
    if "geometry" in step.get("stops", {}):
        contact += (_partners(step["entry_stops"]["geometry"]),
                    _partners(step["stops"]["interval_geometry"]),
                    _partners(step["stops"]["geometry"]), step["stops"]["interval_state"])
    if _core_branch(step.get("entry_stops", {})) is not None:
        contact += (_core_branch(step["entry_stops"]), _core_branch(step["stops"]))
    if memory:
        return (*contact,step["stops"]["state"],step["entry_stops"].get("initial_return"))
    return contact


def _shear(face):
    basis = solid_pulse.shear_basis(face["normal"])
    face["shear_tangent_Pa"] = np.einsum("ijk,ik->ij",basis,face["shear_Pa"]).tolist()


def _trajectory(case, ends, count, fields):
    result = stage_reaction.coupled(**case)
    rows = []
    events = []
    previous_branch = previous_face = previous_ties = None
    prior_track = {}
    previous_target = None
    memory = _memory(case["mount"])
    if result["pulse"].get("invalid_since_s") is not None:
        raise ValueError("preload branch changed, cannot form a frozen cycle response")
    for index, interval in enumerate(result["intervals"]):
        if "impulse" in interval:
            active = tuple(np.flatnonzero(interval["impulse"].get("contact_N_s", ())).tolist())
            if "indices" in interval["impulse"]:
                active = tuple(interval["impulse"]["indices"][j] for j in active)
            events.append((("impulse", active),interval["start_s"]))
        stage = interval["stage"]
        sample = stage["samples"][0]
        brakes = {"legacy": sample["brake"]} if "brake" in sample else sample.get("brakes", {})
        if brakes:
            branch = tuple((k, bool(b["sticking"]), int(np.sign(b["slip_m_s"])) if not b["sticking"] else 0)
                           for k,b in sorted(brakes.items()))
            if index == 0 or branch != previous_branch:
                events.append((("brake_branch",branch),interval["start_s"]))
            previous_branch = branch
        for point in stage["samples"]:
            for name, track in sorted(point.get("brake_tracks", {}).items()):
                face = track.get("elastic", {})
                if "plastic_m" in face:
                    branch = tuple(tuple((np.ravel(face[key]) > 0).tolist())
                                   for key in ("pressure_Pa", "capped", "cell_loss_W"))
                    if prior_track.get(name) != branch:
                        events.append((("plastic_track", name, branch), point["time_s"]))
                        prior_track[name] = branch
        identity, times = _events(stage)
        events.extend(zip(identity, times.tolist()))
        steps = result["pulse"]["steps"][2*index:2*index+2]
        entry_s = interval["start_s"]
        for step in steps:
            for label, at in (("entry_stops", entry_s),
                              ("stops", step["time_s"])):
                face = step.get(label, {})
                if "target" in face and "geometry" not in face:
                    target = tuple(face["target"])
                    if target != previous_target:
                        events.append((("material_target",target),at))
                        previous_target = target
                if "geometry" in face:
                    if label == "stops":
                        mid = _partners(face["interval_geometry"])
                        if mid != previous_target:
                            events.append((("area_interval",mid),at))
                            previous_target = mid
                    target = _partners(face["geometry"])
                    if target != previous_target:
                        events.append((("area_target",target),at))
                        previous_target = target
                ties = _core_branch(face)
                if ties is not None and ties != previous_ties:
                    events.append((("tie_tension", ties), at))
                    previous_ties = ties
            entry_s = step["time_s"]
            if memory:
                face = step["stops"]
                branch = tuple(face["state"])
                if "target" in face:
                    branch = (tuple(face["interval_state"]),branch)
                if "initial_return" in step["entry_stops"]:
                    events.append((("initial_return",tuple(step["entry_stops"]["initial_return"])),0.))
                if branch != previous_face:
                    events.append((("friction",branch),step["time_s"]))
                    previous_face = branch
                if "geometry" not in face:
                    _shear(face)
            contact = _contact(step)
            if contact[0]:
                events.append((("solid", *contact),step["time_s"]))
        interval["switches"] = (identity, [_switch(r,memory) for r in steps])
        if interval["end_s"] == ends[len(rows)]:
            sample = dict(stage=stage["samples"][-1], solid=step,
                          controller=stage["restart"].get("controller"))
            events.sort(key=lambda e:e[1])
            rows.append(dict(time_s=interval["end_s"], cycle=len(rows)//count+1,
                             phase=len(rows)%count+1, events=events,
                             values={path:_read(sample,path).tolist() for path in fields}))
            events = []
    return rows, result["intervals"]


def _sample(stage, pulse, fields):
    if any(field.startswith("solid/stops/shear_tangent_Pa/") for field in fields):
        _shear(pulse["steps"][-1]["stops"])
    row = dict(stage=stage["samples"][-1], solid=pulse["steps"][-1],
               controller=stage["restart"].get("controller"))
    return {path:_read(row,path) for path in fields}


def _implicit(cases, intervals, ends, fields, delta, grids=None):
    """Differentiate the reaction and optional thermal residuals locally."""
    paths = []
    for case in cases:
        if case.get("auto_impact") is not None or any("impact" in row for row in case.get("loads") or ()):
            case["stage"] = stage_reaction._stage_jump.powered(case["stage"])
        stage = case["stage"]
        motion = stage["motion"]
        paths.append(CubicHermiteSpline(motion["times_s"], stage["travel_m"],
                                        motion["velocity_m_s"]))
    previous = [None]*3
    mounts = [case["mount"] for case in cases]
    memory = _memory(mounts[1])
    i = [s["name"] for s in cases[1]["stage"]["stages"]].index(cases[1]["name"])
    response = []
    directions = []
    for index, interval in enumerate(intervals):
        a,b = interval["start_s"], interval["end_s"]
        w = np.array(interval["wrench_N_Nm"])
        if "to_mount_W" in interval:
            w = np.r_[w, interval["to_mount_W"]]
        switched = False
        aligned = [interval]*3
        if grids is not None:
            if any(index >= len(rows) for rows in grids):
                break
            aligned = [rows[index] for rows in grids]
            if any(row["switches"] != interval["switches"] or
                   (row["end_s"] == ends[len(response)]) != (b == ends[len(response)])
                   for row in aligned):
                break
        entries = []
        for j, case in enumerate(cases):
            load = case["loads"][len(response)] if case.get("loads") is not None else {}
            entries.append(stage_reaction._entry(case["stage"], mounts[j], previous[j],
                                                  i, len(response), load, aligned[j]["start_s"],
                                                  case.get("auto_impact"), paths[j](aligned[j]["start_s"],1)))

        def impulse_branch(entry):
            jump = entry[-1]
            if jump is None:
                return None
            return (jump.get("indices"), np.flatnonzero(jump.get("contact_N_s", ())).tolist())

        if any(impulse_branch(entry) != impulse_branch(entries[1]) for entry in entries):
            break

        def trial(j, force, *, accept=False):
            nonlocal switched
            case = cases[j]
            current, mount, entry, load, _ = entries[j]
            row = aligned[j]
            residual, stage, pulse = stage_reaction._trial(
                current,case["name"],mount,load,paths[j],entry,i,
                row["start_s"],row["end_s"],force,case.get("bridge"))
            switches = (_events(stage)[0],
                        [_switch(step,memory) for step in pulse["steps"]])
            if grids is None:
                if memory:
                    switched |= switches[1] != row["switches"][1]
                switched |= bool(switches[0] or any(contact[0] for contact in switches[1]))
            elif accept:
                switched |= switches != row["switches"]
            return residual, stage, pulse

        # dR/dw dw = -dR/dε at held wrench. Each side includes all prior
        # changes to mount, temperature, controller and carriage state.
        h = 1e-6*np.maximum(1.,abs(w))
        jac = np.column_stack([(trial(1,w+d)[0]-trial(1,w-d)[0])/(2*size)
                               for d,size in zip(np.diag(h),h)])
        source = (trial(2,w)[0]-trial(0,w)[0])/(2*delta)
        if switched:
            break
        dw = np.linalg.solve(jac,-source)
        values = []
        for j,sign in enumerate((-1,0,1)):
            _,stage,pulse = trial(j,w+sign*delta*dw,accept=True)
            previous[j] = stage["restart"]
            mounts[j] = dict(mounts[j],restart=pulse["restart"])
            mounts[j].pop("initial",None)
            if b == ends[len(response)]:
                values.append(_sample(stage,pulse,fields))
        if switched:
            break
        item = dict(start_s=a,end_s=b,wrench_N_Nm=dw[:6].tolist(),
                    condition=float(np.linalg.cond(jac)),
                    start_shift_s=(aligned[2]["start_s"]-aligned[0]["start_s"])/(2*delta),
                    end_shift_s=(aligned[2]["end_s"]-aligned[0]["end_s"])/(2*delta))
        if len(dw)==7:
            item["to_mount_W"] = float(dw[6])
        if entries[1][-1] is not None:
            item["impulse"] = {k:((np.asarray(entries[2][-1][k])-entries[0][-1][k])/(2*delta)).tolist()
                               for k in entries[1][-1] if k != "indices"}
        directions.append(item)
        if values:
            response.append(dict(intervals=directions,
                                 fields={k:((values[2][k]-values[0][k])/(2*delta)).tolist()
                                         for k in fields}))
            directions = []
    return response


def solve(*, job, cycles, direction, epsilon, fields, linear_step=None, track_events=False, scales=None):
    """Compare full minus, nominal and plus runs at each original command end."""
    if type(cycles) is not int or cycles < 1 or not 0 < epsilon < np.inf:
        raise ValueError("give positive cycles and epsilon")
    if not fields or not direction or not isinstance(direction,dict):
        raise ValueError("give output fields and a direction keyed by scalar input paths")
    if {"budget","checkpoint"} & job.keys():
        raise ValueError("use a fresh complete coupled job")
    if type(track_events) is not bool or track_events and linear_step is None:
        raise ValueError("track_events requires a linear_step")
    if scales is not None and (not scales or set(scales)-set(fields)
                               or any(not 0<v<np.inf for v in scales.values())):
        raise ValueError("give positive scales for selected output fields")
    runs = [_trajectory(*_case(job, cycles, direction, sign*epsilon), fields)
            for sign in (-1,0,1)]
    minus, nominal, plus = [r[0] for r in runs]
    tangent = []
    if linear_step is not None:
        if not 0 < linear_step < np.inf:
            raise ValueError("positive finite linear_step required")
        if any(k.startswith("stage/motion/controller/") for k in direction):
            raise ValueError("linear_step requires fixed controller clocks")
        cases = [_case(job, cycles, direction, sign*linear_step)[0] for sign in (-1,0,1)]
        grids = None
        if track_events:
            probes = [_trajectory(*_case(job,cycles,direction,sign*linear_step),fields)
                      for sign in (-1,1)]
            grids = [probes[0][1],runs[1][1],probes[1][1]]
        tangent = _implicit(cases,runs[1][1],cases[1]["stage"]["motion"]["times_s"][1:],
                            fields,linear_step,grids)
    samples = []
    previous_norm = {}
    matched = True
    for low,base,high in zip(minus, nominal, plus, strict=True):
        paths = [low,base,high]
        sequences = [[e[0] for e in row["events"]] for row in paths]
        matched = matched and sequences[0] == sequences[1] == sequences[2]
        response = {}
        for field in fields:
            a,b,c = [np.asarray(row["values"][field]) for row in paths]
            if not a.shape == b.shape == c.shape:
                raise ValueError("output shape changed across perturbations")
            response[field] = dict(central=((c-a)/(2*epsilon)).tolist(),
                                   forward=((c-b)/epsilon).tolist(),
                                   backward=((b-a)/epsilon).tolist())
        shifts = None
        if matched:
            shifts = [(high_event[1]-low_event[1])/(2*epsilon)
                      for low_event,high_event in zip(low["events"],high["events"])]
        samples.append(dict(nominal=base, minus=low, plus=high, response=response,
                            event_shift_s=shifts,
                            matched_event_history=matched,
                            implicit=tangent[len(samples)] if matched and len(samples)<len(tangent) else None))
        if scales:
            norm = float(np.linalg.norm(np.concatenate([
                np.ravel(response[k]["central"])/v for k,v in scales.items()])))
            old = previous_norm.get(base["phase"])
            samples[-1].update(scaled_norm=norm, cycle_gain=norm/old if matched and old else None)
            previous_norm[base["phase"]] = norm
    return dict(samples=samples, epsilon=epsilon, direction=direction, linear_step=linear_step,
                scales=scales, track_events=track_events)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    print(json.dumps(solve(**project.loads(parser.parse_args().job.read_text())), allow_nan=False))
