"""Resistors and pumps feeding the wall coolant solver."""
from copy import deepcopy
from math import fsum

import numpy as np
from scipy.sparse.csgraph import connected_components

from ._return_tank import Tank
from ._wall_coolant import _schedule


def _pump_heads(pump, count):
    reversible = pump.get("reversible",False)
    if type(reversible) is not bool:
        raise ValueError("give boolean reversible")
    head = pump["head_Pa"]
    if not reversible:
        return _schedule(head,count,"head_Pa",zero=True)
    values = head if isinstance(head,list) else [head]*(count or 1)
    if (len(values)!=(count or 1) or (count is None and isinstance(head,list))
            or any(type(v) not in (int,float) or not np.isfinite(v) for v in values)):
        raise ValueError("give finite signed pump head_Pa constant or per interval")
    return values


def _operating_point(incidence, pressure, k, resistance, head, curve):
    """Damped Newton on pressure with a monotone signed branch law."""
    free = incidence[k:]
    def evaluate(p):
        drive = incidence.T @ p + head
        slope = np.sqrt(resistance**2 + 4*curve*abs(drive))
        q = 2*drive/(resistance+slope)
        return q, free @ q, slope

    for _ in range(80):
        q, imbalance, slope = evaluate(pressure)
        if np.all(abs(imbalance) <= 1e-12*(abs(free) @ abs(q))):
            return q
        change = np.linalg.solve((free/slope) @ free.T, imbalance)
        for power in range(40):
            trial = pressure.copy()
            trial[k:] -= change*2.**(-power)
            if np.linalg.norm(evaluate(trial)[1]) < np.linalg.norm(imbalance):
                pressure[:] = trial
                break
        else:
            break
    raise RuntimeError("hydraulic operating point unresolved")


def _storage_point(incidence, p, k, slope, driving, curves, columns, top, j, dt):
    """Implicit pressure-volume law with one-sided overflow at each rim."""
    ids = np.array(list(columns))
    unloaded, resistance, rim = np.array([
        tank.column(j, dt, top[i]) for i, tank in columns.items()]).T
    surface = p[ids].copy()
    retained = np.array([tank.excess_fraction(dt) for tank in columns.values()])
    # Start on the spilling branch of every pressure-volume law.
    # A negative spill overestimates pressure. Releasing it can
    # only lower other pressures and hence cannot restore a released spill.
    spilling = np.isfinite(rim)
    while True:
        capped = spilling & (retained == 0.)
        limited = spilling & ~capped
        offset, slope_tank = unloaded.copy(), resistance.copy()
        offset[limited] = rim[limited]+retained[limited]*(unloaded[limited]-rim[limited])
        slope_tank[limited] *= retained[limited]
        p[ids[capped]] = surface[capped]+rim[capped]
        floating = ids[~capped]
        free = np.r_[floating, k:len(p)]
        p[free] = 0.
        # Each floating tank is equivalent to a branch from its base
        # to a prescribed pressure with R = dt * rho_top * g / area.
        extra = np.eye(len(free), len(floating))
        matrix = np.column_stack((incidence[free], extra))
        drive = np.r_[incidence.T @ p + driving, -(surface+offset)[~capped]]
        r = np.r_[slope, slope_tank[~capped]]
        trial = np.linalg.solve((matrix/r) @ matrix.T, -matrix @ (drive/r))
        if curves.any():
            q = _operating_point(matrix, trial, 0, r, drive, np.r_[curves, np.zeros(len(floating))])
        else:
            q = (matrix.T @ trial + drive)/r
        q = q[:len(slope)]
        p[free] = trial
        net = incidence[ids] @ q
        release = spilling & (unloaded-resistance*net < rim)
        if not release.any():
            break
        spilling[release] = False
    for i, rate in zip(ids, net):
        tank = columns[i]
        limit = (tank.limit-tank.capacity[:-1].sum())/tank.cv
        top[i] += dt*(tank.flow[j]-tank.drain[j]-rate)
        top[i] -= max(0., top[i]-limit)*(1.-tank.excess_fraction(dt))
        if tank.expose:
            if top[i]+tank.capacity[:-1].sum()/tank.cv <= 0.:
                raise ValueError(f"tank exhausted at step {j}, reduce net withdrawal")
        elif top[i] <= 0:
            raise ValueError(f"tank top layer exhausted at step {j}, reduce net withdrawal")
    return q


def _transient(incidence, relative, resistance, heads, curves, inertia, steps, initial, columns, shut):
    """Backward Euler on branch flow with simultaneous junction continuity."""
    k = len(relative)
    free = incidence[k:]
    top = {i: tank.capacity[-1]/tank.cv for i, tank in columns.items()}
    previous = np.zeros(len(resistance))
    if initial is not None:
        if (not isinstance(initial, list) or len(initial) != len(resistance)
                or any(type(q) not in (int, float) or not np.isfinite(q) for q in initial)):
            raise ValueError("give finite initial_flow_m3_s per branch")
        previous[:] = initial
        if np.any(abs(free @ previous) > 1e-9*(abs(free) @ abs(previous))):
            raise ValueError("balance initial_flow_m3_s at every mixing junction")
    pressure = np.zeros((len(incidence), len(steps)))
    pressure[:k] = relative
    flow = np.empty_like(heads, dtype=float)
    drop = np.empty_like(flow)
    change = np.empty_like(flow)
    loss = np.empty_like(flow)
    for j, dt in enumerate(steps):
        extra = inertia/dt
        slope = resistance[:,j]+extra
        driving = heads[:, j]+extra*previous
        p = pressure[:, j]
        if shut:
            # Sealed float valves impose zero end flow. Retain the full previous
            # flow for the inertia ledger, even on the first isolated interval.
            active = np.ones(len(slope), bool)
            active[list(shut)] = False
            matrix = incidence[:, active]
            r, d = slope[active], driving[active]
            junctions = matrix[k:]
            source = matrix[:k].T @ p[:k]+d
            try:
                p[k:] = np.linalg.solve((junctions/r) @ junctions.T, -junctions @ (source/r))
            except np.linalg.LinAlgError as exc:
                raise ValueError("float closure isolates an unreferenced circuit") from exc
            q = np.zeros_like(slope)
            if curves[active].any():
                q[active] = _operating_point(matrix, p, k, r, d, curves[active])
            else:
                q[active] = (matrix.T @ p + d)/r
        elif columns:
            q = _storage_point(incidence, p, k, slope, driving, curves, columns, top, j, dt)
        else:
            source = incidence[:k].T @ p[:k]+driving
            p[k:] = np.linalg.solve((free/slope) @ free.T, -free @ (source/slope))
            if curves.any():
                q = _operating_point(incidence, p, k, slope, driving, curves)
            else:
                q = (incidence.T @ p + driving)/slope
        flow[:, j] = q
        drop[:, j] = extra*(q-previous)
        change[:, j] = .5*inertia*(q-previous)*(q+previous)
        loss[:, j] = .5*inertia*(q-previous)**2
        previous = q
    return pressure, flow, dict(inertial_drop_Pa=drop.tolist(),
                                kinetic_change_J=change.tolist(),
                                time_discretization_loss_J=loss.tolist(),
                                kinetic_energy_J=(.5*inertia[:, None]*flow**2).tolist())


def solve(ports, branches, heat_capacity_J_m3K, intervals=None, *, dt_s=None, initial_flow_m3_s=None):
    """Return pressure, signed volume flow and implicit wall coolant inputs.

    A pressure port with temperature is a reservoir. Without temperature
    it sets only the gauge in an otherwise closed component. Each other node is a
    storage-free mixing junction. A positive flow goes from a to b.
    For inertance_Pa_s2_m3 give intervals and a scalar or interval list dt_s.
    Initial flows default to rest. Return end-of-step flows and kinetic energies.
    """
    return _solve(ports, branches, heat_capacity_J_m3K, intervals, dt_s, initial_flow_m3_s, {})


def _solve(ports, branches, heat_capacity_J_m3K, intervals, dt_s, initial_flow_m3_s, columns, shut=()):
    if intervals is not None and (type(intervals) is not int or intervals <= 0):
        raise ValueError("give a positive transient interval count")
    if not ports or not branches:
        raise ValueError("give pressure ports and coolant branches")
    cv = _schedule(heat_capacity_J_m3K, None, "heat_capacity_J_m3K")[0]
    nodes = dict.fromkeys(ports)
    n = intervals or 1
    fixed = np.empty((len(ports), n))
    temperatures = {}
    for j, (name, port) in enumerate(ports.items()):
        if set(port)-{"temperature_K"} != {"pressure_Pa"}:
            raise ValueError("give reservoir pressure_Pa and temperature_K")
        p = port["pressure_Pa"]
        values = p if isinstance(p, list) else [p]*n
        if (isinstance(p, list) and intervals is None or len(values) != n
                or any(type(v) not in (float, int) or not np.isfinite(v) for v in values)):
            raise ValueError("give finite gauge pressure_Pa constant or per interval")
        fixed[j] = values
        if "temperature_K" in port:
            temperatures[name] = _schedule(port["temperature_K"], intervals, "temperature_K")

    resistance, heads, curves, inertia = [], [], [], []
    efficiencies, idle = [], []
    optional = {"pump", "heat_to_segments", "axial_W_K", "exchange", "inertance_Pa_s2_m3"}
    for branch in branches:
        if (set(branch)-optional != {"a", "b", "resistance_Pa_s_m3", "segments"}
                or branch["a"] == branch["b"] or not branch["segments"]):
            raise ValueError("give distinct a and b, resistance_Pa_s_m3 and wall segments")
        inertia.append(_schedule(branch.get("inertance_Pa_s2_m3", 0.), None,
                                 "inertance_Pa_s2_m3", zero=True)[0])
        pump = branch.get("pump", dict(head_Pa=0., curve_Pa_s2_m6=0.))
        if set(pump)-{"drive_efficiency", "idle_loss_W", "reversible"} != {"head_Pa", "curve_Pa_s2_m6"}:
            raise ValueError("give pump head_Pa and curve_Pa_s2_m6")
        efficiency = _schedule(pump.get("drive_efficiency", 1.), intervals, "drive_efficiency")
        if max(efficiency) > 1.:
            raise ValueError("give drive_efficiency at most one")
        efficiencies.append(efficiency)
        idle.append(_schedule(pump.get("idle_loss_W", 0.), intervals, "idle_loss_W", zero=True))
        heads.append(_pump_heads(pump, intervals))
        curves.append(_schedule(pump["curve_Pa_s2_m6"], None, "curve_Pa_s2_m6", zero=True)[0])
        nodes[branch["a"]] = nodes[branch["b"]] = None
        resistance.append(_schedule(branch["resistance_Pa_s_m3"], intervals, "resistance_Pa_s_m3"))
    if not all(isinstance(k, str) and k for k in nodes):
        raise ValueError("give nonempty node names")
    index = {name: i for i, name in enumerate(nodes)}
    incidence = np.zeros((len(nodes), len(branches)))
    for i, branch in enumerate(branches):
        incidence[index[branch["a"]], i] = 1.
        incidence[index[branch["b"]], i] = -1.
    # Reference each component to one of its ports for exact isobaric stops.
    resistance = np.asarray(resistance)
    laplace = (incidence/resistance[:,0]) @ incidence.T
    k = len(ports)
    _, labels = connected_components(laplace != 0, directed=False)
    refs = {label: j for j, label in enumerate(labels[:k])}
    if set(labels)-refs.keys():
        raise ValueError("connect each hydraulic component to a pressure port")
    for i, name in enumerate(ports):
        if i not in columns and name not in temperatures and np.count_nonzero(labels[:k] == labels[i]) != 1:
            raise ValueError("use a single gauge port in a closed component")
    datum = fixed[[refs[label] for label in labels]]
    relative = fixed-datum[:k]
    heads = np.asarray(heads)
    curves = np.asarray(curves)
    diagnostics = {}
    if (not shut and not columns and not any(inertia) and dt_s is None and initial_flow_m3_s is None
            and np.all(resistance == resistance[:,:1])):
        # Retain the multiple-RHS solve for the common constant-resistance case.
        fixed_r = resistance[:,0]
        try:
            free = np.linalg.solve(laplace[k:, k:], -laplace[k:, :k] @ relative
                                   - (incidence[k:]/fixed_r) @ heads)
        except np.linalg.LinAlgError as exc:
            raise ValueError("connect each hydraulic component to a pressure port") from exc
        pressure = np.vstack((relative, free))
        flow = (incidence.T @ pressure + heads)/fixed_r[:, None]
        if curves.any():
            for j in range(n):
                flow[:, j] = _operating_point(incidence, pressure[:, j], k, fixed_r,
                                              heads[:, j], curves)
    else:
        if columns and initial_flow_m3_s is not None and not any(inertia):
            raise ValueError("give positive branch inertance_Pa_s2_m3 to use flow history")
        if any(inertia) or columns:
            if intervals is None or dt_s is None:
                raise ValueError("give intervals and dt_s for fluid inertia")
            steps = _schedule(dt_s, intervals, "dt_s")
        else:
            if dt_s is not None or initial_flow_m3_s is not None:
                raise ValueError("give positive branch inertance_Pa_s2_m3 to use flow history")
            steps = np.ones(n)
        pressure, flow, diagnostics = _transient(incidence, relative, resistance, heads, curves,
                                                  np.asarray(inertia), steps, initial_flow_m3_s, columns, shut)
        if not any(inertia):
            diagnostics = {}
    pump_rise = heads - curves[:, None]*flow*abs(flow)

    # Ideal head source in series with passive pump drag. The drive can
    # recover work in reverse, with the same fractional conversion loss.
    ideal = heads*flow
    efficiency = np.asarray(efficiencies)
    drive_loss = np.asarray(idle) + np.where(ideal >= 0., ideal*(1.-efficiency)/efficiency,
                                             -ideal*(1.-efficiency))
    drag = curves[:, None]*abs(flow)**3
    powers = dict(pressure_power_W=(incidence.T @ pressure)*flow,
                  resistance_heat_W=resistance*flow**2,
                  pump_drag_W=drag, drive_loss_W=drive_loss,
                  pump_heat_W=drag+drive_loss, drive_input_W=ideal+drive_loss)

    def pack(values):
        return values if intervals is not None else values[0]

    diagnostics.update({key: [pack(row.tolist()) for row in values]
                        for key, values in powers.items()})
    streams = []
    for i, (branch, q) in enumerate(zip(branches, flow)):
        a, b = branch["a"], branch["b"]
        # Internal mixing replaces the fallback temperature for nonzero flow.
        inlet = [temperatures.get(b if v < 0 else a, next(iter(temperatures.values()), [300.]*n))[j]
                 for j, v in enumerate(q)]
        streams.append(dict(segments=deepcopy(branch["segments"]),
                            junctions=[None if name in temperatures else name for name in (a, b)],
                            inlet_K=pack(inlet), reverse=pack((q < 0).tolist()),
                            capacity_rate_W_K=pack((cv*abs(q)).tolist())))
        if "heat_to_segments" in branch:
            shares = branch["heat_to_segments"]
            segments = streams[-1]["segments"]
            if not isinstance(shares, dict) or not shares or set(shares)-{"pump", "resistance"}:
                raise ValueError("give heat_to_segments fractions for pump or resistance")
            source = np.zeros((len(segments), n))
            for key, values in shares.items():
                if (not isinstance(values, list) or len(values) != len(segments)
                        or any(type(v) not in (float, int) or not 0 <= v <= 1 for v in values)
                        or fsum(values) > 1.):
                    raise ValueError("give nonnegative fractions per segment summing to at most one")
                source += np.outer(values, powers[key+"_heat_W"][i])
            for segment, watts in zip(segments, source):
                if "source_W" in segment:
                    raise ValueError("use either heat_to_segments or direct segment source_W")
                segment["source_W"] = pack(watts.tolist())
        for key in ("axial_W_K", "exchange"):
            if key in branch:
                streams[-1][key] = deepcopy(branch[key])
    return dict(pressure_Pa={name: pack(p.tolist()) for name, p in zip(nodes, pressure+datum)},
                flow_m3_s=[pack(q.tolist()) for q in flow],
                pump_rise_Pa=[pack(h.tolist()) for h in pump_rise],
                pump_power_W=[pack(w.tolist()) for w in pump_rise*flow],
                net_supply_m3_s={name: pack(q.tolist()) for name, q in zip(ports, incidence[:k] @ flow)
                                 if name in temperatures or index[name] in columns},
                coolant_streams=streams, **diagnostics)


def _align(layer, ports, branches, flow_times_s, cuts=()):
    """Resample interval commands on the joint pump, stage and travel clock."""
    from . import layer_contact

    stage = layer["thermal"]["times_s"]
    clock = np.asarray(flow_times_s, float)
    if (clock.ndim != 1 or len(clock)<2 or not np.isfinite(clock).all()
            or clock[0] != 0 or clock[-1] != stage[-1] or np.any(np.diff(clock)<=0)
            or len(stage) != len(layer["stages"])+1 or stage[0] != 0
            or not np.isfinite(stage).all() or np.any(np.diff(stage)<=0)):
        raise ValueError("give increasing flow_times_s spanning the thermal run from zero")
    switches = np.union1d(clock, cuts)
    if layer.get("travel_m") is not None:
        sites = layer.get("residence_sites_m")
        history = layer_contact.residence(layer, sites) if sites is not None else None
        path = layer_contact._coolant_path(layer, layer["travel_m"], layer.get("travel_substeps"),
                                           layer.get("yaw_rad"), layer.get("yaw_scans"), switches, history)
        times = [0.] + [row[-1] for row in path]
        layer = dict(layer, coolant_times_s=times)
    else:
        times = np.union1d(stage, switches).tolist()
        stages = [layer["stages"][i-1] for i in np.searchsorted(stage, times[1:])]
        layer = dict(layer, stages=stages, thermal=dict(layer["thermal"], times_s=times))
    command = np.searchsorted(clock, times[1:])-1

    def expand(item, keys):
        for key in keys:
            if isinstance(item.get(key), list):
                if len(item[key]) != len(clock)-1:
                    raise ValueError(f"give {key} per flow_times_s interval")
                item[key] = [item[key][i] for i in command]

    ports = {k: dict(p) for k, p in ports.items()}
    for port in ports.values():
        expand(port, ("pressure_Pa", "temperature_K"))
    network = []
    for branch in branches:
        branch = dict(branch, segments=[dict(s) for s in branch["segments"]])
        if "pump" in branch:
            branch["pump"] = dict(branch["pump"])
            expand(branch["pump"], ("head_Pa", "drive_efficiency", "idle_loss_W"))
        for segment in branch["segments"]:
            expand(segment, ("source_W", "h_W_m2K"))
        network.append(branch)
    return layer, ports, network, dict(times_s=times, command_index=command.tolist(),
                                       stage_index=(np.searchsorted(stage, times[1:])-1).tolist())


def _tanks(specs, ports, branches, heat_capacity, commands, count):
    if not isinstance(specs, dict):
        raise ValueError("give return_tanks keyed by closed circuit node")
    if not specs:
        return {}
    # A hydrostatic tank replaces a gauge with a finite pressure boundary.
    neighbors = {}
    for branch in branches:
        a, b = branch["a"], branch["b"]
        neighbors.setdefault(a, set()).add(b)
        neighbors.setdefault(b, set()).add(a)
    pending = [n for n, port in ports.items() if "temperature_K" not in port and n in neighbors]
    closed = set(pending)
    while pending:
        for node in neighbors[pending.pop()]:
            if node not in closed:
                pending.append(node)
                closed.add(node)
    tanks = {}
    for name, spec in specs.items():
        if name not in closed or "temperature_K" in ports.get(name, {}):
            raise ValueError("connect each tank to a closed gauge or hydrostatic circuit without fixing its temperature")
        cv = _schedule(heat_capacity, None, "heat_capacity_J_m3K")[0]
        tanks[name] = Tank(spec, cv, commands, count)
        if tanks[name].gravity is not None and name not in ports:
            raise ValueError("give a pressure-only surface port for each hydrostatic tank")
    return tanks


def _feed_tanks(tanks, streams):
    # Break the thermal loop at each tank after solving the pressure network.
    for stream in streams:
        for side, node in enumerate(stream["junctions"]):
            if node in tanks:
                tank = tanks[node]
                stream["junctions"][side] = None
                for j, reverse in enumerate(stream["reverse"]):
                    if side == int(reverse):
                        stream["inlet_K"][j] = float(tank.state[j, tank.draw])


def couple(layer, ports, branches, heat_capacity_J_m3K, laws, *, tolerance_K,
           max_iterations=30, relaxation=1., initial_flow_m3_s=None, flow_times_s=None,
           return_tanks=None):
    """Iterate the complete wall history against branch temperature tables.

    Optional return_tanks maps closed-circuit node names to mixed or
    layered stores with optional makeup, bleed, level and buoyancy mixing.
    Use a single gauge for a balanced loop, or pressure-only surface
    ports for tanks with gravity_m_s2, area_m2 and tabulated density.
    """
    from . import layer_contact

    if (not 0 < tolerance_K < np.inf or type(max_iterations) is not int or max_iterations < 1
            or not 0 < relaxation <= 1 or len(laws) != len(branches)
            or "coolant_streams" in layer["thermal"]):
        raise ValueError("give one law per branch, positive iteration controls and no existing streams")
    timing = {}
    if "coolant_times_s" in layer:
        raise ValueError("set flow_times_s on couple instead of coolant_times_s")
    if return_tanks and flow_times_s is None and layer.get("travel_m") is not None:
        flow_times_s = layer["thermal"]["times_s"]
    paths = {}
    cuts = []
    if isinstance(return_tanks, dict):
        for name, spec in return_tanks.items():
            if isinstance(spec, dict) and "pickup_m" in spec:
                if flow_times_s is None:
                    flow_times_s = layer["thermal"]["times_s"]
                if len(ports) != 1 or any(b.get("inertance_Pa_s2_m3") for b in branches):
                    raise ValueError("pickup_m needs a single closed gauge and no inertia")
                count = len(flow_times_s)-1
                tank = Tank(spec, _schedule(heat_capacity_J_m3K, None, "heat_capacity_J_m3K")[0],
                            np.arange(count), count)
                paths[name] = tank.events(flow_times_s)
                cuts.extend(paths[name][0])
    if flow_times_s is not None:
        layer, ports, branches, timing = _align(layer, ports, branches, flow_times_s, cuts)
    dt = np.diff(timing.get("times_s", layer["thermal"]["times_s"]))
    commands = timing.get("command_index", np.arange(len(dt)))
    tanks = _tanks({} if return_tanks is None else return_tanks, ports, branches,
                   heat_capacity_J_m3K, commands, len(flow_times_s)-1 if timing else len(dt))
    if paths:
        stopped = np.zeros(len(dt), bool)
        for name, path in paths.items():
            tanks[name].sample(timing["times_s"], path)
            stopped |= tanks[name].dry
        timing["pump_interlock"] = stopped.tolist()
        for branch in branches:
            if "pump" in branch:
                pump = branch["pump"]
                head = _pump_heads(pump, len(dt))
                pump["head_Pa"] = np.where(stopped, 0., head).tolist()
    columns = {i: tanks[name] for i, name in enumerate(ports)
               if name in tanks and tanks[name].gravity is not None}
    timed = bool(columns) or any(branch.get("inertance_Pa_s2_m3") for branch in branches)
    guess, tables = [], []
    for branch, law in zip(branches, laws):
        segmented = "segment_resistance_Pa_s_m3" in law
        key = "segment_resistance_Pa_s_m3" if segmented else "resistance_Pa_s_m3"
        if (set(law)-{"drive_efficiency", "pump_segment"} != {"temperature_K", key, "seed_K"}
                or "resistance_Pa_s_m3" in branch or ("drive_efficiency" in law and
                ("pump" not in branch or "drive_efficiency" in branch["pump"]))):
            raise ValueError("put resistance and any variable pump efficiency only in the law")
        count = len(branch["segments"])
        sensor = law.get("pump_segment")
        if "pump_segment" in law and (type(sensor) is not int or not 0 <= sensor < count
                                     or "drive_efficiency" not in law or not segmented):
            raise ValueError("give a zero-based pump_segment with segmented variable efficiency")
        t = np.asarray(law["temperature_K"], float)
        if (t.ndim != 1 or len(t)<2 or min(t)<=0 or not np.isfinite(t).all()
                or min(np.diff(t))<=0 or not t[0] <= law["seed_K"] <= t[-1]):
            raise ValueError("give increasing positive temperature_K covering seed_K")
        r = np.asarray(law[key], float)
        shape = (count, len(t)) if segmented else t.shape
        if not count or r.shape != shape or not np.isfinite(r).all() or np.any(r <= 0):
            raise ValueError("align positive resistance tables with segments and temperatures")
        efficiency = None
        if "drive_efficiency" in law:
            efficiency = np.asarray(law["drive_efficiency"], float)
            if efficiency.shape != t.shape or not np.all((efficiency > 0) & (efficiency <= 1)):
                raise ValueError("align positive table values and bound efficiency by one")
        tables.append((t, r, efficiency, sensor))
        # Row zero always holds the flow-dependent outlet. Other rows
        # follow the physical segment numbering even during backflow.
        guess.append(np.full((1+count if segmented else 1, len(dt)), law["seed_K"], float))
    residuals = []
    for _ in range(max_iterations):
        network = deepcopy(branches)
        local = []
        for branch, g, (t, r, efficiency, sensor) in zip(network, guess, tables):
            if r.ndim == 2:
                parts = np.array([np.interp(cell, t, v) for cell, v in zip(g[1:], r)])
                local.append(parts.tolist())
                resistance = parts.sum(axis=0)
            else:
                local.append(None)
                resistance = np.interp(g[0], t, r)
            branch["resistance_Pa_s_m3"] = resistance.tolist()
            if efficiency is not None:
                reading = g[0 if sensor is None else sensor+1]
                branch["pump"]["drive_efficiency"] = np.interp(reading, t, efficiency).tolist()
        net = _solve(ports, network, heat_capacity_J_m3K, len(dt),
                     dt.tolist() if timed else None, initial_flow_m3_s, columns)
        _feed_tanks(tanks, net["coolant_streams"])
        job = dict(layer, thermal=dict(layer["thermal"], coolant_streams=net["coolant_streams"]))
        wall = layer_contact.solve(**job)
        rows = [row for row in wall["summary"] if timing or row.get("stage_fraction", 1.) == 1.]
        measured = []
        for i, (t, r, _, _) in enumerate(tables):
            values = []
            for row in rows:
                stream = row["coolant_streams"][i]
                temps = [stream["outlet_K"]]
                if r.ndim == 2:
                    temps.extend(cell["outlet_K"] for cell in stream["segments"])
                values.append(temps)
            m = np.asarray(values).T
            if not np.all((t[0] <= m) & (m <= t[-1])):
                raise ValueError("branch outlet or segment outside temperature_K table")
            measured.append(m)
        histories = {}
        updates = list(zip(measured, guess))
        for name, tank in tanks.items():
            histories[name], targets = tank.history(name, network, rows, dt)
            updates.append((targets, tank.state))
        residuals.append(float(max(np.max(abs(m-g)) for m, g in updates)))
        if residuals[-1] <= tolerance_K:
            return dict(hydraulic=net, layer=wall, branches=network, residuals_K=residuals,
                        evaluated_K=[g[0].tolist() for g in guess],
                        outlet_K=[m[0].tolist() for m in measured],
                        evaluated_segments_K=[g[1:].tolist() for g in guess],
                        segment_resistance_Pa_s_m3=local, **timing,
                        **({"return_tanks": histories} if tanks else {}))
        for m, g in updates:
            g += relaxation*(m-g)
    raise ValueError(f"unresolved hydraulic feedback, maximum mismatch {residuals[-1]} K")
