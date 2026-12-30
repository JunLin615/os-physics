"""Compare complete transient local-feedback trajectories from pressure seeds."""
from copy import deepcopy
from itertools import combinations

import numpy as np

from . import solve
from ._stop_feedback import IterationLimit


def compare(model, initial_Pa=None, restart=None, halvings=None, watch_node=None, limits=None, watch_point=None,
            tolerances_Pa=None, iteration_traces=False, first_trials_K=None):
    """Change only the initial iteration guess, never the initial temperature."""
    case = deepcopy(model)
    if not isinstance(case, dict) or case.get("kind") not in ("parts", "assembly"):
        raise ValueError("supply a parts or assembly model")
    assembly = case["kind"] == "assembly"
    spec = (case if assembly else case["thermal"]).get("stop_feedback")
    if not isinstance(spec, dict) or "slope_W_m2K_Pa" not in spec:
        raise ValueError("supply local pressure feedback")
    if spec.get("first_trial_K") is not None:
        raise ValueError("remove first_trial_K before comparing starts")
    if type(iteration_traces) is not bool or (iteration_traces and (restart is not None or
            (halvings is not None and first_trials_K is None))):
        raise ValueError("iteration_traces requires a boolean and no restart and field guesses for refinement")
    if tolerances_Pa is not None:
        if restart is not None or halvings is not None:
            raise ValueError("use tolerances_Pa on fixed time grids without restart or halvings")
        if (not isinstance(tolerances_Pa, list) or len(tolerances_Pa) < 2
                or any(type(t) not in (float, int) or not 0 < t < np.inf for t in tolerances_Pa)
                or len(set(tolerances_Pa)) != len(tolerances_Pa)):
            raise ValueError("supply at least two distinct positive finite tolerances_Pa")
    minimum = 2 if tolerances_Pa is None else 1
    if first_trials_K is not None:
        if (not assembly or initial_Pa is not None or restart is not None
                or spec.get("initial_Pa", 0.) != 0.):
            raise ValueError("first_trials_K requires an assembly without restart and zero model pressure, "
                             "without initial_Pa comparison")
        _require_surface(case, spec)
        n = len(case["structure"]["nodes_m"])
        if (not isinstance(first_trials_K, list) or len(first_trials_K) < minimum
                or any(not isinstance(field, list) or len(field) != n
                       or any(type(x) not in (int, float) or not 0 < x < np.inf for x in field)
                       for field in first_trials_K)
                or len(set(map(tuple, first_trials_K))) != len(first_trials_K)):
            raise ValueError("supply distinct positive nodal first_trials_K fields")
    elif (not isinstance(initial_Pa, list) or len(initial_Pa) < minimum
            or any(type(p) not in (float, int) or not 0 <= p < np.inf for p in initial_Pa)
            or len(set(initial_Pa)) != len(initial_Pa)):
        if minimum == 1:
            raise ValueError("supply distinct nonnegative initial pressures")
        raise ValueError("supply at least two distinct nonnegative initial pressures")
    if first_trials_K is not None and halvings is not None:
        if watch_node is not None or watch_point is not None or limits is not None:
            raise ValueError("watch and limits settings apply to pressure restart refinement")
        return _field_grids(case, deepcopy(first_trials_K), halvings, iteration_traces)
    watch = None
    if watch_node is not None or watch_point is not None:
        if not assembly or halvings is None:
            raise ValueError("watching pressure requires an assembly and halvings")
        watch = _location(case["structure"], spec.get("stop"), watch_node, watch_point)
    if limits is not None:
        allowed = {"temperature_K", "compression_N", "heat_J"}
        if isinstance(limits, dict) and "disagreement_m2" in limits:
            _require_surface(case, spec)
            allowed.add("disagreement_m2")
        if case.get("stop_windows"):
            allowed.add("mean_duration_s")
        if watch is not None:
            allowed.update(("pressure_Pa", "event_s", "sign_factor"))
        if (halvings is None or not isinstance(limits, dict) or not limits
                or set(limits)-allowed or any(type(v) not in (int, float) or not 0 <= v < np.inf
                                             for v in limits.values())):
            raise ValueError("use nonnegative refinement limits with halvings and a watched location for events")
    if restart is not None:
        if not assembly or not isinstance(restart, dict):
            raise ValueError("restart requires an assembly and restart settings")
        if "spread_m2" in restart:
            _require_surface(case, spec)
            if restart["spread_m2"] is None:
                raise ValueError("supply a nonnegative area spread")
        if set(restart)-{"spread_m2"} != {"depth", "spread_K", "spread_N"}:
            raise ValueError("restart requires depth, spread_K and spread_N")
        if halvings is not None:
            return _refine(case, initial_Pa, restart, halvings, watch, limits)
        return _restart(case, initial_Pa, **restart)
    if halvings is not None:
        raise ValueError("halvings requires restart settings")
    if first_trials_K is not None:
        return _compare(case, deepcopy(first_trials_K), tolerances=tolerances_Pa,
                        traces=iteration_traces, seed_key="first_trial_K")[0]
    return _compare(case, initial_Pa, assembly, tolerances=tolerances_Pa, traces=iteration_traces)[0]


def _bisect_fields(case):
    """Insert midpoints while preserving the assembly's physical schedule."""
    t = np.asarray(case.get("times_s"), float)
    if (t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all() or t[0] != 0
            or not np.all(np.diff(t) > 0)):
        raise ValueError("expected increasing times from zero")
    grid = np.empty(2*len(t)-1)
    grid[::2], grid[1::2] = t, t[:-1]+np.diff(t)/2
    if not np.all(np.diff(grid) > 0):
        raise ValueError("cannot represent time midpoints")
    case["times_s"] = grid.tolist()

    def repeat(source, key):
        values = source.get(key)
        if values is not None and np.ndim(values):
            if np.shape(values) != (len(t)-1,):
                raise ValueError(f"expected one {key} per interval")
            source[key] = np.repeat(values, 2).tolist()

    for source in [case, *(case.get("additional_sources") or {}).values()]:
        repeat(source, "power_scale")
    for bath in [case["stop_feedback"], *case.get("thermal_baths", ())]:
        repeat(bath, "bath_K")
    for key, temperatures in case["fixed_K"].items():
        if np.ndim(temperatures):
            case["fixed_K"][key] = np.interp(grid, t, temperatures).tolist()
    for key in ("pose_indices", "snapshot_indices"):
        if case.get(key) is not None:
            case[key] = [2*i for i in case[key]]


def _field_grids(case, seeds, halvings, traces):
    """Follow each fixed first guess across independent complete solves."""
    if type(halvings) is not int or halvings < 1:
        raise ValueError("positive integer halvings required")
    levels, changes = [], []
    for level in range(halvings+1):
        result, histories = _compare(deepcopy(case), seeds, traces=traces, seed_key="first_trial_K")
        result.update(times_s=case["times_s"], complete=len(histories) == len(seeds))
        if level:
            differences = []
            for i in sorted(histories.keys() & previous.keys()):
                coarse = levels[-1]["trials"][i]
                fine = result["trials"][i]
                delta = histories[i][::2]-previous[i]
                step, node = np.unravel_index(abs(delta).argmax(), delta.shape)
                force = np.subtract(fine["compression_N"][1::2], coarse["compression_N"])
                heat = np.asarray(fine["heat_J"]).reshape(-1, 2).sum(axis=1)-coarse["heat_J"]
                differences.append(dict(trial=i, time_s=levels[-1]["times_s"][int(step)],
                                        node=int(node), signed_K=float(delta[step, node]),
                                        peak_K=float(abs(delta).max()), peak_N=float(abs(force).max()),
                                        interval_heat_change_J=heat.tolist(), net_heat_change_J=float(heat.sum())))
            changes.append(dict(complete=len(differences) == len(seeds), differences=differences))
        levels.append(result)
        previous = histories
        if level < halvings:
            _bisect_fields(case)
    return dict(complete=all(row["complete"] for row in levels), levels=levels, changes=changes)


def _location(mesh, index, node, point):
    from .transfer import _project

    stops = mesh.get("stops", [])
    if type(index) is not int or not 0 <= index < len(stops) or not stops[index].get("clip_P1"):
        raise ValueError("watch a clipped P1 feedback stop")
    faces = stops[index]["faces"]
    if node is not None:
        if point is not None or type(node) is not int or node not in np.asarray(faces):
            raise ValueError("choose one stop node or one material point")
        return dict(watch_node=node, vertices=[node], weights=[1.])
    if not isinstance(point, dict) or set(point)-{"triangle_index"} != {"point_m", "tolerance_m"}:
        raise ValueError("watch_point needs point_m and tolerance_m")
    candidates = []
    ids, weights, report = _project([point["point_m"]], mesh["nodes_m"], faces,
                                    point["tolerance_m"], candidates=candidates)
    if not len(ids):
        raise ValueError("watch point outside stop or beyond tolerance")
    report["candidates"] = candidates
    nearest = report["triangle_indices"][0]
    selected = point.get("triangle_index", nearest)
    by_index = {r["triangle_index"]: r for r in candidates}
    if type(selected) is not int or selected not in by_index:
        raise ValueError("triangle_index must identify an eligible stop face")
    choice = by_index[selected]
    report.update(nearest_triangle_index=nearest, triangle_indices=[selected],
                  distance_m=[choice["distance_m"]], max_distance_m=choice["distance_m"])
    return dict(watch_point=point, vertices=choice["vertices"], weights=choice["weights"],
                projection=report)


def _require_surface(case, spec):
    i = spec.get("stop")
    stops = case.get("structure", {}).get("stops", [])
    if type(i) is not int or not 0 <= i < len(stops) or not stops[i].get("clip_P1"):
        raise ValueError("area changes require a clipped P1 assembly stop")


def _disagreement(surface, left, right):
    """Symmetric difference on the reference triangles, including zero fields."""
    from .overlap import _active
    points = np.asarray(surface["points_m"])
    faces = np.asarray(surface["faces"])
    a, b, c = points[faces].transpose(1, 0, 2)
    areas = .5*np.linalg.norm(np.cross(b-a, c-a), axis=1)
    total = 0.
    for area, p, q in zip(areas, np.asarray(left)[faces], np.asarray(right)[faces]):
        if np.array_equal(p, q):
            continue
        x, y, common = _active(p, q)
        total += area*(max(0., x-common)+max(0., y-common))
    return float(total)


def _history(interval, row, spec):
    # Preserve diagnostic JSON even if the original iteration overflowed.
    out = dict(interval=interval)
    for key in ("trace_Pa", "heat_trace_W", "contact_trace_W"):
        if row.get(key):
            out[key] = [v if np.isfinite(v) else None for v in row[key]]
    limits = {"trace_Pa": spec.get("tolerance_Pa", .01),
              "heat_trace_W": spec.get("reversible_tolerance_W"),
              "contact_trace_W": spec.get("contact_tolerance_W")}
    out["limits"] = {key: value for key, value in limits.items() if key in out}
    out["failed_checks"] = [
        [key for key, limit in out["limits"].items()
         if out[key][i] is None or out[key][i] > limit]
        for i in range(len(out["trace_Pa"]))]
    if "active_area_m2" in row:
        out["active_area_m2"] = row["active_area_m2"]
    if "trial_signed_pressure_Pa" in row:
        change = np.subtract(row["signed_pressure_Pa"], row["trial_signed_pressure_Pa"])
        if np.all(np.isfinite(change)):
            out["last_signed_change_Pa"] = [float(np.min(change)), float(np.max(change))]
    return out


def _compare(case, seeds, assembly=True, watch=None, capture=None, area=False, tolerances=None,
             traces=False, seed_key="initial_Pa"):
    thermal = case if assembly else case["thermal"]
    spec = thermal["stop_feedback"]
    trials, histories, pairs = [], {}, []
    sensors = {}
    inputs = ((p, t) for p in seeds for t in (tolerances or [None]))
    for i, (seed, tolerance) in enumerate(inputs):
        spec[seed_key] = seed
        trial = {seed_key: seed}
        if tolerance is not None:
            trial["tolerance_Pa"] = spec["tolerance_Pa"] = tolerance
        trials.append(trial)
        try:
            result = solve(case)
        except (RuntimeError, ValueError) as exc:
            trial["unresolved"] = str(exc)
            if traces and isinstance(exc, IterationLimit):
                trial["failed_iteration"] = _history(exc.interval, exc.history, spec)
                if getattr(exc, "previous", None):
                    trial["prior_iterations"] = [_history(j, row, spec) for j, row in enumerate(exc.previous)]
            continue
        fields = result if assembly else result["fields"]
        if i == 0 and capture is not None:
            capture.update(fields)
        if "stop_windows" in fields:
            trial["stop_windows"] = fields["stop_windows"]
        rows = [r["stop_feedback"] for r in fields["intervals"]]
        if traces:
            trial["accepted_iterations"] = [_history(j, row, spec) for j, row in enumerate(rows)]
        if tolerance is not None:
            trial.update(first_mismatch_Pa=[r["trace_Pa"][0] for r in rows],
                         final_mismatch_Pa=[r["trace_Pa"][-1] for r in rows])
        if area:
            surface = fields["stop_surface"]
            trial["signed_pressure_Pa"] = rows[0]["signed_pressure_Pa"]
        if watch is not None:
            row = rows[0]
            ids, weights = watch["vertices"], np.asarray(watch["weights"])
            values = [row["signed_pressure_Pa"][row["nodes"].index(k)] for k in ids]
            trial["pressure_Pa"] = float(weights @ values)
            if "snapshot_indices" in case:
                stop = case["structure"]["stops"][spec["stop"]]
                n = np.asarray(stop["normal"], float)
                motion = fields["snapshots"][0]["structure"]["displacement_m"]
                u = weights @ np.asarray(motion)[ids]
                trial["start_Pa"] = float(stop["stiffness_N_m3"] *
                                          (u @ (n/np.linalg.norm(n))-stop["gap_m"]))
        histories[i] = np.asarray(fields["history_K"])
        sensors = {name: sensor for name, sensor in fields.get("thermometers", {}).items()
                   if "readout" in sensor}
        if sensors:
            trial["readouts"] = {name: sensor["readout"] for name, sensor in sensors.items()}
        trial.update(mean_temperature_K=[r["mean_temperature_K"] for r in rows],
                     compression_N=[r["compression_N"] for r in rows],
                     heat_J=[r["heat_J"] for r in rows],
                     iterations=[len(r["trace_Pa"]) for r in rows])
    for i, j in combinations(histories, 2):
        diff = abs(histories[i]-histories[j])
        index, node = np.unravel_index(diff.argmax(), diff.shape)
        pairs.append(dict(trials=[i, j], peak_difference_K=float(diff.max()),
                          sample=int(index), node=int(node),
                          peak_difference_N=float(np.max(abs(np.subtract(
                              trials[i]["compression_N"], trials[j]["compression_N"]))))))
        if sensors:
            from .thermometer import _integrate
            differences = {}
            for name, sensor in sensors.items():
                # Apply common weights after nodal subtraction. A prescribed
                # filter state cancels; a surface-derived initial state need not.
                ids = sensor["indices"]
                delta = (histories[j][:, ids]-histories[i][:, ids]) @ sensor["weights"]
                readout = thermal["thermometers"][name]["readout"]
                initial = None if readout.get("initial_K") is None else 0.
                times = np.asarray(thermal["times_s"], float)
                comparison = _integrate(times, delta, readout["tau_s"], readout["windows_s"],
                                        initial, readout["source"])
                differences[name] = [window["mean_K"] for window in comparison["windows"]]
            pairs[-1]["window_difference_K"] = differences
        if tolerances is not None:
            pairs[-1].update(same_seed=trials[i][seed_key] == trials[j][seed_key],
                             same_tolerance=trials[i]["tolerance_Pa"] == trials[j]["tolerance_Pa"])
        if area:
            pairs[-1]["disagreement_m2"] = _disagreement(
                surface, trials[i]["signed_pressure_Pa"], trials[j]["signed_pressure_Pa"])
    result = dict(trials=trials, pairs=pairs, solved=len(histories))
    if tolerances is not None:
        result["complete"] = len(histories) == len(trials)
    if area and histories:
        result["stop_surface"] = surface
    return result, histories


def _restart(case, seeds, *, depth, spread_K, spread_N, spread_m2=None, _record=False, _watch=None, _area=False):
    """Resolve a piecewise-constant bath history from several guesses per step."""
    if spread_m2 is not None and (type(spread_m2) not in (int, float) or not 0 <= spread_m2 < np.inf):
        raise ValueError("nonnegative finite spread_m2 required")
    if (type(depth) is not int or depth < 0 or
            any(type(v) not in (float, int) or not 0 <= v < np.inf for v in (spread_K, spread_N))):
        raise ValueError("use nonnegative depth and finite nonnegative pressure-start spreads")
    if any(case.get(k) for k in ("fixed_K", "thermal_baths", "radiation", "additional_sources",
                                  "thermometers", "thermal_interfaces", "thermal_straps",
                                  "cavities", "stop_crossings")) or case.get("absorption") is not None:
        raise ValueError("restart requires only a local stop bath and no other drives or sensors")
    times = np.asarray(case.get("times_s"), float)
    if (times.ndim != 1 or len(times) < 2 or not np.isfinite(times).all()
            or times[0] != 0 or np.any(np.diff(times) <= 0)):
        raise ValueError("restart needs increasing times from zero")
    state = case.get("initial_K")
    if state is None:
        raise ValueError("restart needs initial_K")
    case.pop("snapshot_indices", None)
    case.pop("pose_indices", None)
    attempts, accepted = [], []
    baths = np.asarray(case["stop_feedback"].get("bath_K"), float)
    if baths.ndim == 0:
        baths = np.full(len(times)-1, baths)
    if baths.shape != (len(times)-1,) or not np.all((baths > 0) & np.isfinite(baths)):
        raise ValueError("positive bath_K constant or per interval required")
    pending = [(a, b, depth, bath) for a, b, bath in reversed(list(zip(times, times[1:], baths)))]
    heat = 0.
    windows = case.pop("stop_windows", None)
    trace = dict(times_s=[0.], intervals=[])
    geometry = {}
    if _watch is not None or windows is not None:
        case["snapshot_indices"] = [0]
    while pending:
        a, b, budget, bath = pending.pop()
        case["stop_feedback"]["bath_K"] = float(bath)
        case.update(initial_K=state, times_s=[0., float(b-a)])
        capture = {} if windows is not None else None
        row, histories = _compare(case, seeds, watch=_watch, capture=capture,
                                  area=_area or spread_m2 is not None)
        if "stop_surface" in row:
            geometry["stop_surface"] = row.pop("stop_surface")
        row.update(span_s=[float(a), float(b)])
        attempts.append(row)
        if row["solved"] < len(seeds):
            row["reason"] = "unresolved_start"
        elif any(p["peak_difference_K"] > spread_K or p["peak_difference_N"] > spread_N
                 for p in row["pairs"]):
            row["reason"] = "spread"
        elif spread_m2 is not None and any(p["disagreement_m2"] > spread_m2 for p in row["pairs"]):
            row["reason"] = "area_disagreement"
        elif _watch is not None and len({t["pressure_Pa"] > 0 for t in row["trials"]}) > 1:
            row["reason"] = "contact_disagreement"
        else:
            if windows is not None:
                if a == 0:
                    if "stop_surface" not in capture:
                        raise ValueError("stop_windows requires clipped P1 feedback")
                    trace["stop_surface"] = capture["stop_surface"]
                    initial = capture["snapshots"][0]["structure"]
                trace["times_s"].append(float(b))
                trace["intervals"].append(capture["intervals"][0])
            case.pop("snapshot_indices", None)
            row["selected_trial"] = 0
            accepted.append(len(attempts)-1)
            state = histories[0][-1].tolist()
            heat += row["trials"][0]["heat_J"][0]
            if _record:
                row.update(temperature_K=state, cumulative_heat_J=heat)
            continue
        mid = a+(b-a)/2
        if not budget or not a < mid < b:
            return dict(complete=False, attempts=attempts, accepted=accepted, stopped_s=float(a), **geometry)
        pending.extend([(mid, b, budget-1, bath), (a, mid, budget-1, bath)])
    result = dict(complete=True, attempts=attempts, accepted=accepted, temperature_K=state,
                  heat_J=heat, **geometry)
    if windows is not None:
        from ._area_time import observe
        stop = case["structure"]["stops"][trace["stop_surface"]["stop"]]
        result["stop_windows"] = observe(windows, trace, stop, initial)
    return result


def _events(run):
    events = []
    for i in run["accepted"]:
        row = run["attempts"][i]
        a, b = row["span_s"]
        trial = row["trials"][0]
        if a == 0:
            last = trial["start_Pa"]
        p = trial["pressure_Pa"]
        if (last > 0) != (p > 0):
            events.append(dict(entering=p > 0, span_s=[a, b],
                               linear_s=a+(b-a)*last/(last-p)))
        last = p
    return events


def _event_change(a, b):
    if not (a["complete"] and b["complete"]):
        return dict(status="incomplete")
    x, y = a["events"], b["events"]
    if [r["entering"] for r in x] != [r["entering"] for r in y]:
        return dict(status="different_sequence")
    if not x:
        return dict(status="none_detected")
    return dict(status="paired", shifts_s=[v["linear_s"]-u["linear_s"] for u, v in zip(x, y)])


def _check_changes(delta, limits):
    if not delta["complete"]:
        return ["incomplete"]
    if not delta["fully_halved"]:
        return ["partial_refinement"]
    reasons = []
    if "events" in delta:
        events = delta["events"]
        if events["status"] == "different_sequence":
            reasons.append("different_sequence")
        elif "event_s" in limits:
            if events["status"] != "paired":
                reasons.append("no_paired_event")
            elif max(map(abs, events["shifts_s"])) > limits["event_s"]:
                reasons.append("event_s")
    if "sign_factor" in limits and delta["minimum_margin"]["margin_Pa"] <= 0:
        reasons.append("sign_factor")
    reasons.extend(k for k, v in limits.items() if k not in ("event_s", "sign_factor")
                   and delta[k]["absolute"] > v)
    return reasons


def _refine(case, seeds, settings, halvings, watch, limits):
    """Compare accepted endpoints without interpolating across a switch."""
    if type(halvings) is not int or halvings < 1:
        raise ValueError("positive integer halvings required")
    levels, changes = [], []
    area = limits is not None and "disagreement_m2" in limits
    for level in range(halvings+1):
        run = _restart(deepcopy(case), seeds, _record=True, _watch=watch, _area=area, **settings)
        if watch is not None:
            run.update(**watch, events=_events(run))
        levels.append(run)
        accepted = (run["attempts"][i] for i in run["accepted"])
        current = {row["span_s"][1]: row for row in accepted}
        if level:
            delta = dict(complete=run["complete"] and levels[-2]["complete"],
                         same_partition=current.keys() == previous.keys(),
                         common_samples=len(current.keys() & previous.keys()))
            # Retry bisections can already have consumed the next base grid.
            delta["fully_halved"] = bool(delta["complete"] and previous.keys() <= current.keys()
                and all(a < a+(b-a)/2 < b and a+(b-a)/2 in current
                        for a, b in (r["span_s"] for r in previous.values())))
            if watch is not None:
                delta["events"] = _event_change(levels[-2], run)
            if delta["complete"] and "stop_windows" in run:
                old = levels[-2]["stop_windows"]
                shifts = {k: v["mean_duration_s"]-old[k]["mean_duration_s"]
                          for k, v in run["stop_windows"].items()}
                worst = max(shifts, key=lambda k: abs(shifts[k]))
                delta["mean_duration_s"] = dict(absolute=abs(shifts[worst]), window=worst,
                                                shifts_s=shifts)
            changes.append(delta)
            for t in sorted(current.keys() & previous.keys()):
                a, b = previous[t], current[t]
                diff = abs(np.subtract(b["temperature_K"], a["temperature_K"]))
                x, y = a["trials"][0], b["trials"][0]
                values = dict(temperature_K=float(diff.max()),
                              compression_N=abs(x["compression_N"][0]-y["compression_N"][0]),
                              heat_J=abs(b["cumulative_heat_J"]-a["cumulative_heat_J"]))
                if area:
                    values["disagreement_m2"] = _disagreement(
                        run["stop_surface"], x["signed_pressure_Pa"], y["signed_pressure_Pa"])
                if watch is not None:
                    values["pressure_Pa"] = abs(x["pressure_Pa"]-y["pressure_Pa"])
                    if limits is not None and "sign_factor" in limits:
                        margin = abs(y["pressure_Pa"])-limits["sign_factor"]*values["pressure_Pa"]
                        if "minimum_margin" not in delta or margin < delta["minimum_margin"]["margin_Pa"]:
                            delta["minimum_margin"] = dict(margin_Pa=margin, time_s=t,
                                fine_Pa=y["pressure_Pa"], change_Pa=values["pressure_Pa"])
                for name, value in values.items():
                    if name not in delta or value > delta[name]["absolute"]:
                        delta[name] = dict(absolute=value, time_s=t)
                        if name == "temperature_K":
                            delta[name]["node"] = int(diff.argmax())
            if limits is not None:
                delta["unmet"] = _check_changes(delta, limits)
                if not delta["unmet"]:
                    break
        previous = current
        if level < halvings:
            times = np.asarray(case["times_s"], float)
            mid = times[:-1]+np.diff(times)/2
            if np.any((mid <= times[:-1]) | (mid >= times[1:])):
                raise ValueError("time step cannot be halved at this precision")
            case["times_s"] = np.r_[np.column_stack((times[:-1], mid)).ravel(), times[-1]].tolist()
            spec = case["stop_feedback"]
            if np.ndim(spec["bath_K"]):
                spec["bath_K"] = np.repeat(spec["bath_K"], 2).tolist()
    result = dict(levels=levels, changes=changes)
    if limits is not None:
        result.update(limits=limits, within_changes=not changes[-1]["unmet"])
    return result
