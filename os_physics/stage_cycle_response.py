"""Finite directional responses over repeated stage and solid commands."""
import argparse
from copy import deepcopy
import json
from pathlib import Path

import numpy as np

from scipy.interpolate import CubicHermiteSpline

from . import project, stage_reaction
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
        if keys[0] not in {"stage","mount","loads"} or keys[:3] == ["stage","motion","times_s"]:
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


def _trajectory(case, ends, count, fields):
    result = stage_reaction.coupled(**case)
    rows = []
    events = []
    for index, interval in enumerate(result["intervals"]):
        stage = interval["stage"]
        identity, times = _events(stage)
        events.extend(zip(identity, times.tolist()))
        for step in result["pulse"]["steps"][2*index:2*index+2]:
            changed = step.get("stops",{}).get("changed",[])
            if changed:
                events.append((("solid", tuple(changed)),step["time_s"]))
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
    row = dict(stage=stage["samples"][-1], solid=pulse["steps"][-1],
               controller=stage["restart"].get("controller"))
    return {path:_read(row,path) for path in fields}


def _implicit(cases, intervals, ends, fields, delta):
    """Differentiate the six residuals locally at each nominal interval."""
    paths = []
    for case in cases:
        stage = case["stage"]
        motion = stage["motion"]
        paths.append(CubicHermiteSpline(motion["times_s"], stage["travel_m"],
                                        motion["velocity_m_s"]))
    previous = [None]*3
    mounts = [case["mount"] for case in cases]
    i = [s["name"] for s in cases[1]["stage"]["stages"]].index(cases[1]["name"])
    response = []
    directions = []
    for interval in intervals:
        a,b = interval["start_s"], interval["end_s"]
        w = np.array(interval["wrench_N_Nm"])
        switched = False

        def trial(j, force):
            nonlocal switched
            case = cases[j]
            load = case["loads"][len(response)] if case.get("loads") is not None else {}
            residual, stage, pulse = stage_reaction._trial(
                case["stage"],case["name"],mounts[j],load,paths[j],previous[j],i,a,b,force)
            if (stage["events"] or stage.get("rail_events")
                    or any(step.get("stops",{}).get("changed") for step in pulse["steps"])):
                switched = True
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
            _,stage,pulse = trial(j,w+sign*delta*dw)
            previous[j] = stage["restart"]
            mounts[j] = dict(mounts[j],restart=pulse["restart"])
            mounts[j].pop("initial",None)
            if b == ends[len(response)]:
                values.append(_sample(stage,pulse,fields))
        if switched:
            break
        directions.append(dict(start_s=a,end_s=b,wrench_N_Nm=dw.tolist(),
                               condition=float(np.linalg.cond(jac))))
        if values:
            response.append(dict(intervals=directions,
                                 fields={k:((values[2][k]-values[0][k])/(2*delta)).tolist()
                                         for k in fields}))
            directions = []
    return response


def solve(*, job, cycles, direction, epsilon, fields, linear_step=None):
    """Compare full minus, nominal and plus runs at each original command end."""
    if type(cycles) is not int or cycles < 1 or not 0 < epsilon < np.inf:
        raise ValueError("give positive cycles and epsilon")
    if not fields or not direction or not isinstance(direction,dict):
        raise ValueError("give output fields and a direction keyed by scalar input paths")
    if {"budget","checkpoint"} & job.keys():
        raise ValueError("use a fresh complete coupled job")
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
        tangent = _implicit(cases,runs[1][1],cases[1]["stage"]["motion"]["times_s"][1:],
                            fields,linear_step)
    samples = []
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
        samples.append(dict(nominal=base, minus=low, plus=high, response=response,
                            matched_event_history=matched,
                            implicit=tangent[len(samples)] if len(samples)<len(tangent) else None))
    return dict(samples=samples, epsilon=epsilon, direction=direction, linear_step=linear_step)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    print(json.dumps(solve(**project.loads(parser.parse_args().job.read_text())), allow_nan=False))
