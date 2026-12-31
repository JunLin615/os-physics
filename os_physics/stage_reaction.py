"""Implicit six-component impulse exchange between a carriage and a P1 mount."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import root

from . import project, solve, solid_pulse, stage_base, _stage_jump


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


def _entry(stage, mount, previous, i, index, load, a, automatic=None, travel_speed=None):
    keys = {"impulse_N_s", "impulse_Ns_Nms", "impact"}
    jump = None
    command = a == stage["motion"]["times_s"][index]
    applied = load if command else {k:v for k,v in load.items() if k not in keys}
    if automatic is not None:
        state = mount["restart"]["state"] if previous else mount.get("initial", {})
        n = len(mount["structure"]["nodes_m"])
        stops = solid_pulse._Stops(mount["stops"], n)
        depth = stops.depth(np.ravel(state.get("relative_m", np.zeros(3*n))))
        speed = stops.B @ np.ravel(state.get("velocity_m_s", np.zeros(3*n)))
        if np.any(depth > automatic["gap_tolerance_m"]):
            raise ValueError("automatic impact overrun, reduce event_s and max_exchange_s")
        seated = np.flatnonzero(depth >= 0)
        if len(seated) and (np.any(speed[seated] > 0) or keys & applied.keys()):
            applied = dict(applied, impact=dict(automatic, indices=seated.tolist()))
    if keys & applied.keys():
        stage, mount, previous, jump = _stage_jump.apply(
            stage, mount, previous, i, index, applied, travel_speed)
        if automatic is not None and "impact" in applied:
            jump["indices"] = applied["impact"]["indices"]
    return stage, mount, previous, {k:v for k,v in load.items() if k not in keys}, jump


def _trial(stage, name, mount, load, path, previous, i, a, b, w, bridge=None):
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
    held[i] = w[:6]
    if bridge is not None:
        weights = np.asarray(bridge["weights"], float)
        nnode = len(mount["structure"]["nodes_m"])
        if (weights.shape != (nnode,) or np.min(weights) < 0
                or not abs(weights.sum()-1) < 1e-12
                or not 0 < bridge["conductance_W_K"] < np.inf
                or set(bridge) != {"weights", "conductance_W_K"}):
            raise ValueError("bridge needs unit-sum nonnegative weights and positive conductance")
        m["power_W"] = motion.get("power_W", 0.) - w[6]
        power = np.asarray(load.get("power_W", np.zeros(nnode)), float)
        if power.shape != (nnode,):
            raise ValueError("one power_W per mount node")
        load = dict(load, power_W=(power+weights*w[6]).tolist())
    m["wrench_N_Nm"] = held.tolist()
    response = solve(job)
    case = stage_base._drive(job,name,mount,[load],response)
    pulse = solid_pulse.solve(**dict(case,base_impulse=True))
    impulse = np.sum([s["on_base_N_s"]+s["on_base_Nm_s"]
                      for s in pulse["steps"]],axis=0)
    residual = w[:6]-impulse/(b-a)
    if bridge is not None:
        hot = response["motion"]["samples"][-1]["temperature_K"]
        cold = weights @ pulse["steps"][-1]["temperature_K"]
        if min(hot, cold) <= 0:
            raise ValueError("nonpositive bridge temperature")
        residual = np.r_[residual, w[6]-bridge["conductance_W_K"]*(hot-cold)]
    return residual, response["motion"], pulse


def coupled(*, stage, name, mount, loads=None, event_s=1e-9,
            tolerance_N=1e-8, tolerance_Nm=1e-10, max_calls=60, max_exchange_s=None,
            budget=None, checkpoint=None, bridge=None, tolerance_W=1e-8, auto_impact=None,
            partner_leaves=None, partner_fraction=None):
    """Return exchange intervals, stage states and a continuous pulse history."""
    if {"restart", "segments", "pivot_m", "readout"} & mount.keys():
        raise ValueError("use a fresh mount without an embedded readout")
    if budget is not None and (type(budget) is not int or budget < 1):
        raise ValueError("positive integer interval budget required")
    if max_exchange_s is not None and not 0 < max_exchange_s < np.inf:
        raise ValueError("positive finite max_exchange_s required")
    if partner_leaves is not None:
        if (type(partner_leaves) is not int or partner_leaves < 1
                or not isinstance(mount.get("stops"),dict)
                or mount["stops"].get("search") != "swept"):
            raise ValueError("positive partner_leaves requires swept contact")
        from ._stage_windows import audit
    if partner_fraction is not None and (
            partner_leaves is None or type(partner_fraction) not in (float,int)
            or not 0 < partner_fraction <= 1):
        raise ValueError("partner_fraction requires partner_leaves and a fraction in (0,1]")
    motion = stage["motion"]
    if "entry_heat_J" in motion:
        raise ValueError("use impact to deposit instantaneous energy")
    if auto_impact is not None:
        if (not isinstance(mount.get("stops"), list) or not mount["stops"]
                or any("impact" in row for row in loads or ())
                or set(auto_impact) != {"restitution","gap_tolerance_m","stage_fraction","weights"}
                or not 0 < auto_impact["restitution"] <= 1
                or not 0 <= auto_impact["gap_tolerance_m"] < np.inf):
            raise ValueError("give nodal stops and isolated auto_impact rebounds without manual impacts")
        stage = _stage_jump.powered(stage)
    if loads and any("impact" in row for row in loads):
        stage = _stage_jump.powered(stage)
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
    if bridge is not None:
        if not 0 < tolerance_W < np.inf or "thermal" not in motion:
            raise ValueError("bridge needs stage thermal capacity and positive tolerance_W")
        scale = np.r_[scale,tolerance_W]
    intervals, steps = [], []
    previous = None
    wrench = np.zeros(len(scale))
    clock = motion.get("controller")
    a = 0.

    axes = np.array([s.get("axis", [0.]*3) for s in stage["stages"][:i+1]])
    request = solid_pulse._digest([stage, name, mount, loads, event_s,
                                   tolerance_N, tolerance_Nm, max_calls, max_exchange_s]
                                   + ([] if bridge is None else [bridge, tolerance_W])
                                   + ([] if auto_impact is None else [auto_impact])
                                   + ([] if partner_leaves is None else [partner_leaves])
                                   + ([] if partner_fraction is None else [partner_fraction]))
    if checkpoint is not None:
        state = checkpoint["state"]
        if checkpoint["digest"] != solid_pulse._digest([request, state]):
            raise ValueError("coupled checkpoint or request mismatch")
        previous = state["stage"]
        mount = dict(mount, restart=state["mount"])
        mount.pop("initial", None)
        wrench = np.array(state["wrench_N_Nm"])
        a = state["time_s"]

    for index, (end, command) in enumerate(zip(times[1:], loads)):
        while a < end:
            current, mount, previous, load, jump = _entry(
                stage, mount, previous, i, index, command, a, auto_impact, path(a,1))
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
                        current,name,mount,load,path,previous,i,a,b,w,bridge)
                    trial.update(stage=trajectory,pulse=pulse)
                    return mismatch/scale

                # Relative finite differences vanish on nearly balanced axes.
                def jacobian(w):
                    base = residual(w)
                    h = 1e-6*np.maximum(1.,abs(w))
                    return np.column_stack([(residual(w+d)-base)/step
                                            for d,step in zip(np.diag(h),h)])

                fit = root(residual,wrench,jac=jacobian,
                           options={"diag":np.ones(len(scale)),"xtol":1e-12,"maxfev":max_calls})
                error = residual(fit.x)
                if not np.all(np.abs(error)<=1):
                    raise ValueError(f"reaction unresolved at {a} s, scaled residual {error}")
                calls += trial["calls"]
                return fit.x, error, trial

            def changed(result):
                return any(step.get("stops", {}).get("changed")
                           for step in result["pulse"]["steps"])

            refinements = 0
            witnesses = []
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
                if partner_leaves is not None:
                    movement = [] if partner_fraction is not None else None
                    windows, witness = audit(mount, trial["pulse"]["steps"], event_s,
                                             partner_leaves, movement=movement)
                    if witness is not None and a < witness < b and (cut is None or witness < cut):
                        witnesses.append(dict(trial_end_s=b, time_s=witness))
                        cut = witness
                    if movement is not None:
                        for peak in movement:
                            peak["over_limit"] = peak["fraction"] > partner_fraction
                        worst = max(movement,key=lambda p:p["fraction"])
                        mid = a + .5*(b-a)
                        if worst["over_limit"] and b-a > 2*event_s and (cut is None or mid < cut):
                            if not a < mid < b:
                                raise ValueError("partner refinement time unresolved")
                            witnesses.append(dict(trial_end_s=b,time_s=mid,movement=worst))
                            cut = mid
                if cut is None:
                    break
                b = cut
            else:
                raise ValueError("event alignment unresolved")
            wrench = fitted
            pulse = trial["pulse"]
            if auto_impact is not None:
                stop = pulse["steps"][-1]["stops"]
                if min(stop["gap_m"]) < -auto_impact["gap_tolerance_m"]:
                    raise ValueError("automatic impact overrun, reduce event_s and max_exchange_s")
            steps.extend(pulse["steps"])
            intervals.append(dict(start_s=a,end_s=b,wrench_N_Nm=wrench[:6].tolist(),
                                  residual_N_Nm=(scale*error)[:6].tolist(),calls=calls,
                                  solid_bracket_s=bracket,
                                  energy=_ledger(trajectory,pulse,wrench[:6],i,axes),
                                  refinements=attempt+refinements,stage=trajectory))
            if partner_leaves is not None:
                intervals[-1].update(partner_windows=windows, partner_probes=witnesses)
                if movement is not None:
                    intervals[-1]["partner_movement"] = movement
            if jump is not None:
                intervals[-1]["impulse"] = jump
            if bridge is not None:
                intervals[-1].update(to_mount_W=float(wrench[6]), residual_W=float(scale[6]*error[6]))
                intervals[-1]["energy"]["to_mount_J"] = float(wrench[6]*(b-a))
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
