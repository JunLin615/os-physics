"""Implicit six-component impulse exchange between a carriage and a P1 mount."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import root

from . import project, solve, solid_pulse, stage_base


def _ledger(stage, pulse, wrench, i, axes):
    left, right = stage["samples"]
    pose = np.subtract(right["pose_m_rad"][i], left["pose_m_rad"][i])
    travel = np.subtract(right["travel_m"], left["travel_m"])[:i+1] @ axes
    # Only the pose part enters effective_work_J. The prescribed motion
    # actuator carries the rest of the interface work.
    pose_work = float(wrench @ pose)
    travel_work = float(wrench[:3] @ travel)
    steps = pulse["steps"]

    def total(key):
        return sum(row.get(key, 0.) for row in steps)

    change = steps[-1]["energy_J"] - steps[0]["before_J"] + total("kinetic_correction_delta_J")
    base = total("base_work_J")
    applied = total("nodal_work_J")
    loss = total("damping_J") + total("slip_J")
    switch = total("switch_J")
    parameter = total("parameter_work_J")
    shear = total("shear_discretization_J")
    return dict(stage_delta_J=right["mechanical_J"]-left["mechanical_J"],
                stage_residual_J=stage["imbalance_J"], pose_work_J=pose_work,
                travel_work_J=travel_work, mount_delta_J=change, base_work_J=base,
                interface_defect_J=base + pose_work + travel_work,
                nodal_work_J=applied, projection_base_work_J=total("projection_base_work_J"),
                switch_J=switch, parameter_work_J=parameter, loss_J=loss,
                shear_discretization_J=shear,
                mount_residual_J=change-base-applied-switch-parameter+loss+shear,
                stored_J=total("stored_J"), rejected_J=total("rejected_J"),
                input_J=total("input_J"), thermal_residual_J=total("thermal_residual_J"))


def _trial(stage, name, mount, load, path, previous, i, a, b, w):
    """One held-wrench evaluation from fixed entry states."""
    motion = stage["motion"]
    times = motion["times_s"]
    n = len(stage["stages"])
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
    held = np.zeros((n,6))
    held[i] = w
    m["wrench_N_Nm"] = held.tolist()
    response = solve(job)
    case = stage_base._drive(job,name,mount,[load],response)
    pulse = solid_pulse.solve(**dict(case,base_impulse=True))
    impulse = np.sum([s["on_base_N_s"]+s["on_base_Nm_s"]
                      for s in pulse["steps"]],axis=0)
    return w-impulse/(b-a), response["motion"], pulse


def coupled(*, stage, name, mount, loads=None, event_s=1e-9,
            tolerance_N=1e-8, tolerance_Nm=1e-10, max_calls=60, max_exchange_s=None,
            budget=None, checkpoint=None):
    """Return exchange intervals, stage states and a continuous pulse history."""
    if {"restart", "segments", "pivot_m", "readout"} & mount.keys():
        raise ValueError("use a fresh mount without an embedded readout")
    if budget is not None and (type(budget) is not int or budget < 1):
        raise ValueError("positive integer interval budget required")
    if max_exchange_s is not None and not 0 < max_exchange_s < np.inf:
        raise ValueError("positive finite max_exchange_s required")
    motion = stage["motion"]
    if {"restart", "variation", "spectrum", "perturbation", "wrench_N_Nm"} & motion.keys():
        raise ValueError("use a fresh stage without uncoupled sensitivities or wrench")
    times = np.asarray(motion["times_s"], float)
    if times[0] != 0 or not all(0 < x < np.inf for x in (event_s,tolerance_N,tolerance_Nm)):
        raise ValueError("start at zero and give positive finite coupling tolerances")
    path = CubicHermiteSpline(times, stage["travel_m"], motion["velocity_m_s"])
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

    axes = np.array([s.get("axis", [0.]*3) for s in stage["stages"][:i+1]])
    request = solid_pulse._digest([stage, name, mount, loads, event_s,
                                   tolerance_N, tolerance_Nm, max_calls, max_exchange_s])
    if checkpoint is not None:
        state = checkpoint["state"]
        if checkpoint["digest"] != solid_pulse._digest([request, state]):
            raise ValueError("coupled checkpoint or request mismatch")
        previous = state["stage"]
        mount = dict(mount, restart=state["mount"])
        mount.pop("initial", None)
        wrench = np.array(state["wrench_N_Nm"])
        a = state["time_s"]

    for end, load in zip(times[1:], loads):
        while a < end:
            b = float(end)
            if max_exchange_s is not None and b-a > max_exchange_s:
                # Equal subdivisions avoid a tiny final remainder.
                b = a + (b-a)/np.ceil((b-a)/max_exchange_s)
                if not b > a:
                    raise ValueError("exchange clock unresolved")
            if clock:
                period = clock["period_s"]
                tick = previous["controller"]["tick"] if previous else 1
                lag = clock.get("extra_delay_s",0.)
                arrival = (tick-1)*period+lag
                b = min(b,arrival if arrival>a else tick*period)
                if not b>a:
                    raise ValueError("controller clock unresolved")
            calls = 0

            def exchange(b):
                nonlocal calls
                trial = {"calls":0}

                def residual(w):
                    trial["calls"] += 1
                    mismatch, trajectory, pulse = _trial(
                        stage,name,mount,load,path,previous,i,a,b,w)
                    trial.update(stage=trajectory,pulse=pulse)
                    return mismatch/scale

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
                calls += trial["calls"]
                return fit.x, error, trial

            def changed(result):
                return any(step.get("stops", {}).get("changed")
                           for step in result["pulse"]["steps"])

            refinements = 0
            for attempt in range(64):
                fitted, error, trial = exchange(b)
                bracket = None
                # Re-solve the whole interval for each bracket probe.
                # A changed branch in either half counts. Keep the
                # changed side for acceptance, then recheck stage cuts.
                if changed(trial):
                    left = a
                    while b-left > event_s:
                        mid = left + (b-left)/2
                        if not left < mid < b:
                            raise ValueError("solid event time unresolved")
                        candidate = exchange(mid)
                        if changed(candidate[2]):
                            b = mid
                            fitted, error, trial = candidate
                        else:
                            left = mid
                        refinements += 1
                    bracket = [left, b]
                trajectory = trial["stage"]
                events = trajectory["events"] + trajectory.get("rail_events",[])
                cut = min((e["time_s"] for e in events if a+event_s<e["time_s"]<b-event_s),
                          default=None)
                if cut is None:
                    break
                b = cut
            else:
                raise ValueError("event alignment unresolved")
            wrench = fitted
            pulse = trial["pulse"]
            steps.extend(pulse["steps"])
            intervals.append(dict(start_s=a,end_s=b,wrench_N_Nm=wrench.tolist(),
                                  residual_N_Nm=(scale*error).tolist(),calls=calls,
                                  solid_bracket_s=bracket,
                                  energy=_ledger(trajectory,pulse,wrench,i,axes),
                                  refinements=attempt+refinements,stage=trajectory))
            previous = trajectory["restart"]
            mount = dict(mount,restart=pulse["restart"])
            mount.pop("initial",None)
            a = b
            if len(intervals) == budget and a < times[-1]:
                state = dict(stage=previous, mount=pulse["restart"],
                             wrench_N_Nm=wrench.tolist(), time_s=a)
                saved = dict(state=state, digest=solid_pulse._digest([request, state]))
                return dict(intervals=intervals, pulse=dict(pulse,steps=steps),
                            complete=False, checkpoint=saved)
    return dict(intervals=intervals,pulse=dict(pulse,steps=steps),complete=True,checkpoint=None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    parser.add_argument("--budget", type=int)
    parser.add_argument("--previous", type=Path)
    args = parser.parse_args()
    job = project.loads(args.job.read_text())
    if args.budget is not None:
        job["budget"] = args.budget
    if args.previous:
        saved = project.loads(args.previous.read_text())["checkpoint"]
        if not saved:
            parser.error("previous page already complete")
        job["checkpoint"] = saved
    print(json.dumps(coupled(**job), allow_nan=False))
