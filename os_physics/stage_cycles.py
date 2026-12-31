"""Compare repeated full stage trajectories at matching command phases."""
from copy import deepcopy
import hashlib
import json

import numpy as np

from .stage_stack import _numbers


def _read(row, path):
    try:
        for part in path.split("/"):
            if isinstance(row, list):
                if not part.isdecimal():
                    raise ValueError
                row = row[int(part)]
            else:
                row = row[part]
        data = np.asarray(row)
        if data.size and data.dtype.kind in "iuf" and np.isfinite(data).all():
            return data.astype(float)
    except (KeyError, TypeError, IndexError, ValueError):
        pass
    raise ValueError(f"expected finite numeric stage field at {path}")


def _events(motion):
    records = []
    for source in ("events", "rail_events"):
        for event in motion.get(source, []):
            identity = tuple(event.get(k) for k in ("event","stage","pad","wall","brake"))
            records.append((event["time_s"], source, identity))
    records.sort(key=lambda item: item[0])
    return [r[1:] for r in records], np.array([r[0] for r in records])


def _maximum(a, b):
    if a.shape != b.shape:
        raise ValueError("stage field changed shape between cycles")
    return float(np.max(abs(a-b),initial=0.))


def stream(job, *, limits, max_cycles, confirmations, event_tolerance_s,
           queue_tolerance_N=None, restart=None, checkpoint=None, save=False):
    """Yield each solved cycle and sampled repeatability audit until confirmed or exhausted."""
    from . import solve

    if any(type(x) is not int or x < 1 for x in (max_cycles, confirmations)):
        raise ValueError("max_cycles and confirmations must be positive integers")
    if not isinstance(limits,dict) or not limits or not all(isinstance(k,str) and k for k in limits):
        raise ValueError("give limits keyed by sample paths")
    limits = {k:float(_numbers(x,(),k)) for k,x in limits.items()}
    event_tol = float(_numbers(event_tolerance_s,(),"event_tolerance_s"))
    if min(event_tol,*limits.values()) < 0:
        raise ValueError("require nonnegative repeatability tolerances")
    spec = deepcopy(job)
    motion = spec["motion"]
    if "restart" in motion:
        raise ValueError("supply a cycle restart separately")
    times = _numbers(motion["times_s"],(len(spec["travel_m"]),),"times_s")
    if len(times) < 2 or not (np.diff(times)>0).all():
        raise ValueError("give an increasing cycle clock")
    period = times[-1]-times[0]
    inputs = [spec["travel_m"], motion["velocity_m_s"]]
    inputs.extend(group["command"] for group in motion.get("pad_brakes",{}).values())
    if any(not np.array_equal(series[0],series[-1]) for series in inputs):
        raise ValueError("close travel, velocity and brake commands over the cycle")
    sampled = "controller" in motion
    if sampled:
        tick = float(_numbers(motion["controller"]["period_s"],(),"period_s"))
        queue_tol = float(_numbers(queue_tolerance_N,(),"queue_tolerance_N"))
        if tick <= 0. or queue_tol < 0.:
            raise ValueError("check controller period and queue_tolerance_N")
        ticks = round(period/tick)
        if ticks < 1 or abs(period-ticks*tick)>4*np.spacing(period):
            raise ValueError("cycle must span whole controller periods")
    elif queue_tolerance_N is not None:
        raise ValueError("queue_tolerance_N requires a controller")

    origin = times[0] if restart is None else restart["boundary"]["time_s"]
    previous, streak = None, 0
    first = 1
    if save or checkpoint is not None:
        def digest(value):
            raw = json.dumps(value,sort_keys=True,allow_nan=False,separators=(",",":"))
            return hashlib.sha256(raw.encode()).hexdigest()
        key = digest([job,limits,confirmations,event_tol,queue_tolerance_N])
        if checkpoint is not None:
            state = checkpoint["state"]
            if (restart is not None or key!=state["request"] or digest(state)!=checkpoint["digest"]
                    or state["streak"]>=confirmations or state["cycle"]>=max_cycles):
                raise ValueError("check cycle checkpoint, criteria and remaining cycles")
            first,origin = state["cycle"]+1,state["origin"]
            restart,streak = state["restart"],state["streak"]
            previous = ({k:np.asarray(v) for k,v in state["fields"].items()},
                        [(name,tuple(event)) for name,event in state["events"]],
                        np.asarray(state["phase"]),np.asarray(state["queue"]) if sampled else None)
    for cycle in range(first,max_cycles+1):
        start = origin+(cycle-1)*period
        motion["times_s"] = (start+(times-times[0])).tolist()
        motion["times_s"][-1] = float(origin+cycle*period)
        if restart is not None:
            motion.pop("initial",None)
            motion["restart"] = restart
            if "variation" in motion:
                motion["variation"] = {}
        result = solve(spec)
        out = result["motion"]
        restart = deepcopy(out["restart"])
        fields = {k:np.stack([_read(row,k) for row in out["samples"]]) for k in limits}
        sequence, phase = _events(out)
        phase -= start
        queue = None
        if sampled:
            history = restart["controller"]
            queue = np.r_[np.ravel(history["commands_N"]),history.get("held_N",[])]
        check = None
        if previous is not None:
            old, events, when, prior = previous
            drift = {k:_maximum(fields[k],old[k]) for k in limits}
            timing = _maximum(phase,when) if sequence == events else None
            passed = timing is not None and timing <= event_tol and all(
                drift[k] <= limits[k] for k in limits)
            check = dict(max_change=drift, same_events=sequence==events, event_drift_s=timing)
            if sampled:
                check["queue_drift_N"] = _maximum(queue,prior)
                passed = passed and check["queue_drift_N"] <= queue_tol
            streak = streak+1 if passed else 0
        previous = fields, sequence, phase, queue
        confirmed = streak >= confirmations
        record = dict(cycle=cycle, comparison=check, consecutive=streak, confirmed=confirmed, result=result)
        if save and not confirmed:
            state = dict(request=key,restart=deepcopy(restart),origin=float(origin),streak=streak,
                         cycle=cycle,fields={k:v.tolist() for k,v in fields.items()},
                         events=sequence,phase=phase.tolist(),queue=queue.tolist() if sampled else None)
            record["checkpoint"] = dict(state=state,digest=digest(state))
        yield record
        if confirmed:
            break


def solve(job, *, limits, max_cycles, confirmations, event_tolerance_s,
          queue_tolerance_N=None, checkpoint=None):
    """Keep the last full cycle, compact earlier comparisons and a continuation if unresolved."""
    comparisons = []
    for row in stream(job,limits=limits,max_cycles=max_cycles,confirmations=confirmations,
                      event_tolerance_s=event_tolerance_s,queue_tolerance_N=queue_tolerance_N,
                      checkpoint=checkpoint,save=True):
        comparisons.append({k:row[k] for k in ("cycle","comparison","consecutive","confirmed")})
    return dict(comparisons=comparisons,confirmed=row["confirmed"],last=row["result"],
                checkpoint=row.get("checkpoint"))
