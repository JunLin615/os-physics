"""Implicit six-component impulse exchange between a carriage and a P1 mount."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import root

from . import project, solve, solid_pulse, stage_base


def coupled(*, stage, name, mount, loads=None, event_s=1e-9,
            tolerance_N=1e-8, tolerance_Nm=1e-10, max_calls=60):
    """Return exchange intervals, stage states and a continuous pulse history."""
    if {"restart", "segments", "pivot_m", "readout"} & mount.keys():
        raise ValueError("use a fresh mount without an embedded readout")
    motion = stage["motion"]
    if {"restart", "variation", "spectrum", "perturbation", "wrench_N_Nm"} & motion.keys():
        raise ValueError("use a fresh stage without uncoupled sensitivities or wrench")
    times = np.asarray(motion["times_s"], float)
    if times[0] != 0 or not all(0 < x < np.inf for x in (event_s,tolerance_N,tolerance_Nm)):
        raise ValueError("start at zero and give positive finite coupling tolerances")
    path = CubicHermiteSpline(times, stage["travel_m"], motion["velocity_m_s"])
    n = len(stage["stages"])
    i = [s["name"] for s in stage["stages"]].index(name)
    if loads is None:
        loads = [{} for _ in times[1:]]
    if len(loads) != len(times)-1:
        raise ValueError("one load per original interval")
    scale = np.repeat([tolerance_N,tolerance_Nm],3)
    intervals, steps = [], []
    previous = None
    wrench = np.zeros(6)
    clock = motion.get("controller")
    a = 0.

    for end, load in zip(times[1:], loads):
        while a < end:
            b = float(end)
            if clock:
                period = clock["period_s"]
                tick = previous["controller"]["tick"] if previous else 1
                lag = clock.get("extra_delay_s",0.)
                arrival = (tick-1)*period+lag
                b = min(b,arrival if arrival>a else tick*period)
                if not b>a:
                    raise ValueError("controller clock unresolved")
            for attempt in range(32):
                pair = [a,b]
                m = dict(motion,times_s=pair,velocity_m_s=path(pair,1).tolist())
                if previous:
                    m.pop("initial",None)
                    m["restart"] = previous
                if "pad_brakes" in motion:
                    m["pad_brakes"] = {
                        k:dict(law,command=np.interp(pair,times,law["command"]).tolist())
                        for k,law in motion["pad_brakes"].items()}
                job = dict(stage,travel_m=path(pair).tolist(),motion=m)
                trial = {"calls":0}

                def residual(w):
                    trial["calls"] += 1
                    held = np.zeros((n,6))
                    held[i] = w
                    m["wrench_N_Nm"] = held.tolist()
                    response = solve(job)
                    case = stage_base._drive(job,name,mount,[load],response)
                    pulse = solid_pulse.solve(**dict(case,base_impulse=True))
                    impulse = np.sum([s["on_base_N_s"]+s["on_base_Nm_s"]
                                      for s in pulse["steps"]],axis=0)
                    trial.update(stage=response["motion"],pulse=pulse)
                    return (w-impulse/(b-a))/scale

                # Relative finite differences vanish on nearly balanced axes.
                def jacobian(w):
                    base = residual(w)
                    h = 1e-6*np.maximum(1.,abs(w))
                    return np.column_stack([(residual(w+d)-base)/step
                                            for d,step in zip(np.diag(h),h)])

                fit = root(residual,wrench,jac=jacobian,
                           options={"diag":np.ones(6),"xtol":1e-12,"maxfev":max_calls})
                error = residual(fit.x)
                if not np.all(np.abs(error)<=1):
                    raise ValueError(f"reaction unresolved at {a} s, scaled residual {error}")
                trajectory = trial["stage"]
                events = trajectory["events"] + trajectory.get("rail_events",[])
                cut = min((e["time_s"] for e in events if a+event_s<e["time_s"]<b-event_s),
                          default=None)
                if cut is None:
                    break
                # Re-solve the shortened interval from the last accepted states.
                b = cut
            else:
                raise ValueError("event alignment unresolved")
            wrench = fit.x
            pulse = trial["pulse"]
            steps.extend(pulse["steps"])
            intervals.append(dict(start_s=a,end_s=b,wrench_N_Nm=wrench.tolist(),
                                  residual_N_Nm=(scale*error).tolist(),calls=trial["calls"],
                                  refinements=attempt,stage=trajectory))
            previous = trajectory["restart"]
            mount = dict(mount,restart=pulse["restart"])
            mount.pop("initial",None)
            a = b
    return dict(intervals=intervals,pulse=dict(pulse,steps=steps))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    print(json.dumps(coupled(**project.loads(parser.parse_args().job.read_text())),allow_nan=False))
