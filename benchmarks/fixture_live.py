"""Synthetic bath switch with quasi-static pressure and local P1 heat return."""
import argparse
import json

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu

from .fixture_cuts import quadrature
from .fixture_events import consistent, exponential_samples
from .fixture_impulse_heat import (frozen_history, frozen_temperature, heat,
                                   moving_robin, temporal_robin)
from .fixture_dynamic import advance, balance, defect, exposure, rest, vertical
from .fixture_feedback import study
from .fixture_flux import _tetra
from .fixture_pressure import bracket, impulse
from .fixture_transfer import BATH, GAP, SIZE, _mechanical, _shoe, basis, mesh


def stations():
    """Fixed bench coordinates of the 45 original shoe vertices."""
    x, y = np.meshgrid(np.linspace(.018, SIZE[0], 5), np.linspace(0., SIZE[1], 9))
    return np.column_stack((x.ravel(), y.ravel(), np.zeros(x.size)))


def sample_events(history):
    """Sign changes or endpoint zeros only, with no uniqueness claim."""
    events = []
    for a, b in zip(history, history[1:]):
        x, y = (np.asarray(row["excess_K"]) for row in (a, b))
        for index in np.flatnonzero(x*y <= 0.):
            events.append(dict(station=int(index), start_s=a["time_s"], end_s=b["time_s"],
                               start_K=x[index], end_K=y[index]))
    return events


def start_motion(initial, run):
    """Switch the cut law stopping criterion only after static equilibrium."""
    if "dynamic_tolerance_N" in run:
        value = run["dynamic_tolerance_N"]
        if "cut_law" not in initial or not 0 < value < np.inf:
            raise ValueError("positive dynamic force tolerance and cut law required")
        initial["tolerance_N"] = value
    return rest(initial)


def transient(run, steps, duration_s=.004, *, bath_K=299.98, mass="lumped",
              frozen=False, exponential=False, snapshots=None, max_iterations=12, tolerance_K=1.e-9,
              density=None, alpha_per_s=0., beta_s=0., max_updates=16, pressure_depth=None,
              impulse_depth=None, defect_tolerance_N=None, heat_depth=None, heat_order=None,
              heat_space_order=None, front_depth=0, heat_moments=False, local_heat=False,
              max_front_depth=None, first_pulse_J=None, pulse_steps=1, thermal_trace=None):
    """Iterate pressure with implicit Euler or use frozen cooling and exponential samples."""
    if (mass not in ("lumped", "consistent") or type(frozen) is not bool
            or any(type(k) is not int or k < 1 for k in (steps, max_iterations))
            or not all(0 < v < np.inf for v in (duration_s, bath_K, tolerance_K))):
        raise ValueError("expected positive time, counts, tolerance and bath, and known mass")
    if type(exponential) is not bool or (exponential and not frozen):
        raise ValueError("matrix exponential requires frozen cooling pressure")
    if type(local_heat) is not bool or (local_heat and heat_depth is None):
        raise ValueError("local heat requires a heat integration depth")
    if type(heat_moments) is not bool or (heat_moments and heat_depth is None):
        raise ValueError("heat moments require a heat integration depth")
    if type(front_depth) is not int or front_depth < 0 or (front_depth and heat_space_order is None):
        raise ValueError("front depth requires spatial heat integration")
    if max_front_depth is not None and (not local_heat or heat_space_order is None
                                        or type(max_front_depth) is not int or max_front_depth < front_depth):
        raise ValueError("adaptive front needs local spatial heat and max depth >= start depth")
    if heat_space_order is not None:
        if heat_order is not None or type(heat_space_order) is not int or heat_space_order < 2:
            raise ValueError("specify only one heat integration order, spatial order >= 2")
        from functools import partial
        operator, order = partial(temporal_robin, depth=front_depth), heat_space_order
    else:
        operator, order = moving_robin, heat_order
    if order is not None and (type(order) is not int or order < 1
                                   or density is None or frozen):
        raise ValueError("moving Robin integration requires positive order and live dynamics")
    if heat_depth is not None and (type(heat_depth) is not int or heat_depth < 0
                                   or density is None or frozen):
        raise ValueError("moving heat requires nonnegative depth and dynamic pressure feedback")
    if defect_tolerance_N is not None and (impulse_depth is None or not 0 <= defect_tolerance_N < np.inf):
        raise ValueError("expected impulse depth and nonnegative imbalance tolerance")
    if impulse_depth is not None and (type(impulse_depth) is not int or impulse_depth < 0 or density is None):
        raise ValueError("impulse requires nonnegative depth and dynamic mechanics")
    if density is None and (alpha_per_s or beta_s):
        raise ValueError("damping requires dynamic mechanics")
    if density is not None and (not 0 < density < np.inf or not 0 <= alpha_per_s < np.inf
                                or not 0 <= beta_s < np.inf):
        raise ValueError("positive density and nonnegative damping required")
    if "unresolved" in run:
        return dict(unresolved=run["unresolved"])
    if (run["method"] != "P1" or run["mechanical_temperature"] != "Q1"
            or "extra_temperature" in run):
        raise ValueError("expected direct P1 cooling and Q1 mechanical temperature")
    counts, solid = run["thermal"], run["mechanical"]
    dt = duration_s/steps
    xyz, K = _tetra(counts, 3)[:2]
    cells = np.asarray(mesh(counts, SIZE, "bench")["tetrahedra"])
    capacity = np.bincount(cells.ravel())*np.prod(SIZE)*2.4e6/(4*len(cells))
    C = consistent(cells, capacity) if mass == "consistent" else diags(capacity)
    top = np.flatnonzero(xyz[:, 2] == SIZE[2])
    free = np.setdiff1d(np.arange(len(xyz)), top)
    if thermal_trace is not None and order is None:
        raise ValueError("thermal trace requires moving heat integration")
    if (type(pulse_steps) is not int or not 1 <= pulse_steps <= steps
            or (first_pulse_J is None and pulse_steps != 1)):
        raise ValueError("pulse duration must span whole steps within the history")
    if first_pulse_J is not None:
        pulse = np.asarray(first_pulse_J, dtype=float)
        if (exponential or pulse.shape != capacity.shape or not np.isfinite(pulse).all()
                or pulse[top].any()):
            raise ValueError("implicit pulse needs finite free-node energies")
    coords = np.asarray(mesh(solid, SIZE, "bench")["nodes_m"])
    transfer = basis(coords, counts, "P1")
    observe = basis(stations(), counts, "P1")
    settings = dict(plane=solid[0]//10, layers=solid[2], gap_nm=GAP)
    offset = 300.-bath_K
    t = np.asarray(run["thermal_delta_K"])+offset

    initial = {} if density is not None else None
    previous = candidate = None
    diagnostics = {}

    def trial(frame):
        nonlocal candidate, diagnostics
        candidate, u, diagnostics = advance(initial, previous, frame, density, dt,
                                            alpha_per_s=alpha_per_s, beta_s=beta_s,
                                            max_updates=max_updates)
        return u

    shoe = edges = last_shoe = last_rate = last_t = None

    def contact(state):
        nonlocal shoe, edges
        motion = {}
        tilt = _mechanical("P1", transfer @ (state-offset), settings, run["depth"],
                           trace=motion, reverse_z=run["reverse_z"], trilinear=True,
                           linearization=initial if previous is None else None,
                           step=trial if previous is not None else None,
                           cut_order=run.get("cut_order"), tolerance_N=run.get("tolerance_N", 1.e-11))
        edges = motion["mid_edges"]
        shoe = _shoe(coords, motion, settings["plane"])
        base, area, points, force = quadrature(shoe, "P1", counts[0]//10, 12)
        H = basis(points, counts, "P1")
        return tilt, base, area, (H, force, H.T @ diags(.4*force) @ H)

    try:
        tilt, base, area, law = contact(t)
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), failed_step=0, history=[])
    G = basis(base, counts, "P1")
    background = K+G.T @ diags(2500*area) @ G
    flux = 2*run.get("heater_W", 0.)*base[:, 0]/(SIZE[0]**2*SIZE[1])
    load = G.T @ (area*(2500*(BATH-bath_K)+flux))
    system = background+C/dt
    rows = []
    result = dict(thermal=counts, mechanical=solid, reverse_z=run["reverse_z"], stop_depth=run["depth"],
                  bath_K=bath_K, mass=mass, frozen=frozen, steps=steps, duration_s=duration_s,
                  tolerance_K=tolerance_K, stations_m=stations().tolist(), history=rows)

    if first_pulse_J is not None:
        result.update(first_pulse_J=pulse.tolist(), pulse_steps=pulse_steps)
    if heat_order is not None:
        result["heat_order"] = heat_order
    if heat_space_order is not None:
        result.update(heat_space_order=heat_space_order, front_depth=front_depth)
    if max_front_depth is not None:
        result.update(max_front_depth=max_front_depth, heat_depth=heat_depth, front_checks=[])
    if "cut_order" in run:
        result.update(cut_order=run["cut_order"], tolerance_N=run["tolerance_N"])
    if pressure_depth is not None:
        result["pressure_depth"] = pressure_depth
    if density is not None:
        previous = start_motion(initial, run)
        if "cut_law" in initial:
            result.update(dynamic_tolerance_N=initial["tolerance_N"])
        result.update(density_kg_m3=density, alpha_per_s=alpha_per_s, beta_s=beta_s,
                      max_updates=max_updates)

    previous_bound = None

    def record(step, reaction, **details):
        nonlocal previous, last_shoe, last_rate, last_t, previous_bound
        start_shoe, start_rate = last_shoe, last_rate
        if candidate is not None:
            previous = candidate
            details["dynamic"] = diagnostics
        if previous is not None:
            speed = np.zeros_like(initial["initial"])
            speed[initial["free"]] = previous[1]
            a, b = speed[initial["probe_dofs"]]
            details["tilt_rate_nrad_s"] = (a-b)*1e9/.008
            if impulse_depth is not None:
                details["vertical"] = vertical(initial, previous, density, diagnostics.get("stop_N"))
                if last_shoe is not None:
                    details["impulse"] = impulse(last_shoe, shoe, last_rate, dt, impulse_depth)
                    details["balance"] = balance(rows[-1]["vertical"], details["vertical"], dt,
                                                   alpha_per_s, details["impulse"])
            if heat_depth is not None:
                if last_shoe is not None:
                    details["shoe_heat"] = heat(last_shoe, shoe, last_rate, last_t, t, counts,
                                                dt, heat_depth, moments=heat_moments, local=local_heat)
                last_t = t
            if heat_depth is not None or impulse_depth is not None or order is not None:
                field = speed.reshape(-1, 3)
                velocity = dict(displacement_m=field[:len(coords)], mid_edges=edges,
                                mid_displacement_m=field[len(coords):])
                last_shoe = shoe
                last_rate = _shoe(coords, velocity, settings["plane"], gap_nm=0.)
        if pressure_depth is not None:
            details["pressure"] = bracket(shoe, pressure_depth)
        if snapshots is not None:
            snapshots.append(transfer @ (t-offset))
        H, force, _ = law
        theta = H @ t
        watts = .4*force*theta
        if "shoe_heat" in details:
            details["shoe_heat"]["endpoint_J"] = dt*watts.sum()
            if local_heat:
                local = details["shoe_heat"]
                ids = np.array(local["node_ids"])
                lo, hi = np.asarray(local["nodal_J"]).T
                loads = {"endpoint": dt*(H.T @ watts)[ids]}
                if "moving_heat_J" in details:
                    loads["moving"] = details.pop("moving_nodal")[ids]
                    local["frozen_pressure_error"] = frozen_temperature(
                        local, details.pop("required_J"), capacity, free, observe, mass)
                    previous_bound = frozen_history(
                        local["frozen_pressure_error"], previous_bound, start_shoe, shoe,
                        start_rate, dt, capacity, free, observe, mass)
                    local["frozen_history_error"] = previous_bound
                for name, load in loads.items():
                    local[name+"_nodal_J"] = load.tolist()
                    local[name+"_outside_ids"] = ids[(load < lo) | (load > hi)].tolist()
            if heat_moments:
                moment = dt*((H.T @ watts) @ xyz[:, :2] - watts.sum()*np.array([.018, 0.]))
                details["shoe_heat"]["endpoint_moment_Jm"] = moment.tolist()
            if "moving_heat_J" in details:
                details["heat_difference_J"] = [details["moving_heat_J"]-details["shoe_heat"][key]
                                                for key in ("upper_J", "lower_J")]
        rows.append(dict(time_s=step*dt, tilt_nrad=tilt, excess_K=(observe @ t).tolist(),
                         reaction_N=reaction, cooling_force_N=force.sum(),
                         outgoing_W=watts.clip(min=0).sum(), incoming_W=-watts.clip(max=0).sum(),
                         dissipation_WK=watts @ theta, **details))

    static = {}
    if initial is not None and "cut_law" in initial:
        static["initial_contact"] = dict(residual_N=initial["initial_residual_N"],
                                         updates=initial["initial_updates"],
                                         force_N=initial["initial_stop_N"], tilt_nrad=tilt)
    record(0, law[1].sum(), **static)
    if exponential:
        result["integrator"] = "matrix exponential"
        samples = exponential_samples(background+law[2], load, capacity, top, t, duration_s,
                                      steps, cells=cells if mass == "consistent" else None)
    for step in range(1, steps+1):
        if exponential:
            t = samples[step-1]
            try:
                tilt, _, _, updated = contact(t)
            except ArithmeticError as exc:
                result.update(unresolved=str(exc), failed_step=step)
                break
            record(step, updated[1].sum())
            continue
        if max_front_depth is not None:
            depth = front_depth
            operator = partial(temporal_robin, depth=depth)
        rhs = load+C @ t/dt
        if step <= pulse_steps and first_pulse_J is not None:
            rhs = rhs+pulse/(dt*pulse_steps)
        guess = t
        # Seed each coupled step with the previously accepted endpoint pressure.
        robin, history_load = law[2], np.zeros_like(t)
        for iteration in range(1, max_iterations+1):
            A = system+robin
            new = t.copy()
            new[free] = splu(A[free][:, free].tocsc()).solve(
                rhs[free]-history_load[free]-A[free][:, top] @ t[top])
            mismatch = np.max(abs(new-guess))
            try:
                tilt, _, _, updated = contact(new)
            except ArithmeticError as exc:
                result.update(unresolved=str(exc), failed_step=step, failed_iteration=iteration)
                break
            if not frozen:
                law = updated
            robin = law[2]
            if order is not None:
                old, robin = operator(last_shoe, shoe, last_rate, dt, counts, order)
                history_load = old @ t
            residual = ((system+robin) @ new+history_load-rhs)[free]
            if frozen or (mismatch <= tolerance_K and (order is None or iteration >= 2)):
                exchange = {}
                if order is not None:
                    energy = dt*(robin @ new+history_load)
                    if max_front_depth is not None:
                        bounds = heat(last_shoe, shoe, last_rate, t, new, counts, dt,
                                      heat_depth, local=True)
                        ids = np.asarray(bounds["node_ids"], dtype=int)
                        lo, hi = np.asarray(bounds["nodal_J"]).T
                        outside = ids[~((lo <= energy[ids]) & (energy[ids] <= hi))]
                        total_ok = bool(bounds["lower_J"] <= energy.sum() <= bounds["upper_J"])
                        result["front_checks"].append(dict(
                            step=step, iteration=iteration, depth=depth, total_inside=total_ok,
                            outside_ids=outside.tolist(), inverted_ids=bounds["inverted_ids"],
                            tilt_nrad=tilt, moving_heat_J=energy.sum()))
                        if bounds["inverted_ids"] or bounds["lower_J"] > bounds["upper_J"]:
                            result.update(unresolved="inverted heat interval", failed_step=step)
                            break
                        if len(outside) or not total_ok:
                            if depth == max_front_depth:
                                result.update(unresolved="front depth exhausted", failed_step=step)
                                break
                            # Reuse the rejected trial only as a predictor.
                            # t, previous, last_shoe and last_rate stay at the accepted step.
                            depth += 1
                            operator = partial(temporal_robin, depth=depth)
                            old, robin = operator(last_shoe, shoe, last_rate, dt, counts, order)
                            history_load = old @ t
                            guess = new
                            continue
                        exchange["accepted_front_depth"] = depth
                    exchange["moving_heat_J"] = energy.sum()
                    if local_heat:
                        exchange["moving_nodal"] = energy
                        exchange["required_J"] = dt*(rhs-system @ new)
                    if heat_moments:
                        exchange["moving_moment_Jm"] = (energy @ (xyz[:, :2]-[.018, 0.])).tolist()
                if thermal_trace is not None:
                    thermal_trace.append(dict(start=t, end=new, free=free, observe=observe,
                                              start_nm=last_shoe, end_nm=shoe, rate_nm_s=last_rate,
                                              old=old, robin=robin, system=system, rate=C/dt))
                t = new
                record(step, updated[1].sum(), iterations=iteration, last_update_K=mismatch,
                       residual_W=np.max(abs(residual)), **exchange)
                break
            guess = new
        else:
            result.update(unresolved="pressure iteration limit", failed_step=step,
                          last_update_K=mismatch, residual_W=np.max(abs(residual)))
            break
        if "unresolved" in result:
            break
    result["sample_events"] = sample_events(rows)
    if "unresolved" not in result:
        result["mean_nrad"] = sum(a["tilt_nrad"]+b["tilt_nrad"]
                                  for a, b in zip(rows, rows[1:]))/(2*steps)
        if density is not None:
            result["dynamic_exposure"] = exposure(rows, 0., rows[-1]["time_s"])
            if order is not None:
                result["moving_heat_J"] = sum(r["moving_heat_J"] for r in rows[1:])
            if heat_depth is not None:
                result["shoe_heat"] = {key: sum(r["shoe_heat"][key] for r in rows[1:])
                                       for key in ("lower_J", "upper_J", "endpoint_J")}
            if heat_moments:
                for key in ("moment_Jm", "endpoint_moment_Jm"):
                    result["shoe_heat"][key] = np.sum([r["shoe_heat"][key] for r in rows[1:]], axis=0).tolist()
                if order is not None:
                    result["moving_moment_Jm"] = np.sum([r["moving_moment_Jm"] for r in rows[1:]],
                                                        axis=0).tolist()
            if heat_depth is not None and order is not None:
                result["outside_heat_steps"] = [i for i, row in enumerate(rows[1:], 1)
                                                if not row["heat_difference_J"][0] <= 0.
                                                <= row["heat_difference_J"][1]]
            if impulse_depth is not None:
                result["defect"] = defect(rows, defect_tolerance_N)
                result["impulse"] = {key: sum(r["impulse"][key] for r in rows[1:])
                                     for key in ("lower_Ns", "upper_Ns")}
        if steps % 2 == 0:
            result["coarse_mean_nrad"] = sum(a["tilt_nrad"]+b["tilt_nrad"]
                                             for a, b in zip(rows[::2], rows[2::2]))/steps
            result["simpson_nrad"] = (4*result["mean_nrad"]-result["coarse_mean_nrad"])/3
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, nargs="+", default=[4])
    parser.add_argument("--plane", type=int, default=4)
    parser.add_argument("--layers", type=int, default=8)
    parser.add_argument("--mechanical-layers", type=int, default=4)
    parser.add_argument("--duration-s", type=float, default=.004)
    parser.add_argument("--pressure-depth", type=int)
    parser.add_argument("--impulse-depth", type=int)
    parser.add_argument("--heat-depth", type=int)
    parser.add_argument("--local-heat", action="store_true")
    parser.add_argument("--heat-moments", action="store_true")
    parser.add_argument("--front-depth", type=int, default=0)
    parser.add_argument("--max-front-depth", type=int)
    rule = parser.add_mutually_exclusive_group()
    rule.add_argument("--heat-order", type=int)
    rule.add_argument("--heat-space-order", type=int)
    parser.add_argument("--defect-tolerance-N", type=float)
    parser.add_argument("--cut-order", type=int)
    parser.add_argument("--tolerance-N", type=float, default=1.e-11)
    parser.add_argument("--stop-depth", type=int, default=2)
    parser.add_argument("--density", type=float, help="dynamic mass density in kg/m³")
    parser.add_argument("--alpha-per-s", type=float, default=0.)
    parser.add_argument("--beta-s", type=float, default=0.)
    parser.add_argument("--reverse-z", action="store_true")
    control = parser.add_mutually_exclusive_group()
    control.add_argument("--compare-frozen", action="store_true")
    control.add_argument("--exponential", action="store_true")
    args = parser.parse_args()
    if ((args.heat_order is not None or args.heat_space_order is not None or args.heat_depth is not None)
            and (args.compare_frozen or args.exponential or args.density is None)):
        parser.error("moving heat requires --density without frozen or exponential controls")
    size = (10*args.plane+1)*(2*args.plane+1)*(args.layers+1)
    source = study("P1", args.plane, args.layers, 1, args.mechanical_layers,
                   trilinear=True, include_temperature=True, reverse_z=args.reverse_z, depth=args.stop_depth,
                   heater_W=1.e-5, initial_delta_K=np.full(size, .1),
                   cut_order=args.cut_order, tolerance_N=args.tolerance_N)
    for n in args.steps:
        for name in ("lumped", "consistent"):
            for fixed in ([False, True] if args.compare_frozen else [args.exponential]):
                row = transient(source, n, args.duration_s, mass=name, frozen=fixed,
                                exponential=args.exponential, density=args.density,
                                alpha_per_s=args.alpha_per_s, beta_s=args.beta_s,
                                pressure_depth=args.pressure_depth, impulse_depth=args.impulse_depth,
                                defect_tolerance_N=args.defect_tolerance_N, heat_depth=args.heat_depth,
                                heat_order=args.heat_order, heat_space_order=args.heat_space_order,
                                front_depth=args.front_depth, heat_moments=args.heat_moments,
                                local_heat=args.local_heat, max_front_depth=args.max_front_depth)
                print(json.dumps(row, allow_nan=False), flush=True)
