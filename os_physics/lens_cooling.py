"""Pressure-driven cooling for one implicit mirror and lens time interval."""
import numpy as np

from . import hydraulic, thermal


def interval(circuit, i, count, previous_flow):
    """Select commands on the command clock and carry only accepted inertia."""
    def select(row, *keys):
        result = dict(row)
        for key in keys:
            if isinstance(row.get(key), list):
                if len(row[key]) != count or isinstance(row[key][i], list):
                    raise ValueError(f"give one {key} per interval")
                result[key] = row[key][i]
        return result

    ports = {name: select(port, "temperature_K", "pressure_Pa")
             for name, port in circuit["ports"].items()}
    branches = []
    for branch in circuit["branches"]:
        item = select(branch, "resistance_Pa_s_m3")
        if "pump" in branch:
            item["pump"] = select(branch["pump"], "head_Pa", "drive_efficiency", "idle_loss_W")
        branches.append(item)
    row = dict(circuit, ports=ports, branches=branches)
    if previous_flow is not None and any(b.get("inertance_Pa_s2_m3") for b in branches):
        row["initial_flow_m3_s"] = previous_flow
    return row


def _branch(branch, guess):
    row = dict(branch)
    ids = row.pop("nodes")
    if set(row) & {"segments", "exchange", "axial_W_K"}:
        raise ValueError("use nodes and thermal links for the jacket")
    row["segments"] = [dict(node=i) for i in ids]
    if "law" in row:
        law = row.pop("law")
        if ("resistance_Pa_s_m3" in row or
                set(law) != {"temperature_K", "segment_resistance_Pa_s_m3"}):
            raise ValueError("give either constant branch resistance or segment law")
        t = np.asarray(law["temperature_K"], float)
        r = np.asarray(law["segment_resistance_Pa_s_m3"], float)
        if (t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all() or t[0] <= 0
                or np.any(np.diff(t) <= 0) or r.shape != (len(ids), len(t))
                or not np.isfinite(r).all() or np.any(r <= 0)):
            raise ValueError("give increasing positive temperature_K and positive resistance per segment")
        if np.any((guess[ids] < t[0]) | (guess[ids] > t[-1])):
            raise ValueError("jacket temperature outside resistance law")
        row["resistance_Pa_s_m3"] = float(sum(np.interp(guess[i], t, v) for i, v in zip(ids, r)))
    return row


def solve(network, power_W, auxiliary_offset, *, ports, branches, heat_capacity_J_m3K,
          source, tolerance_K, max_iterations=50, relaxation=1., initial_flow_m3_s=None,
          return_nodes=None, flow_times_s=None, window_s=None, _shut=()):
    """Advance one load window, optionally splitting it on a separate fluid clock.

    return_nodes maps hydraulic junctions to mixed, constant-volume thermal
    nodes. List commands follow flow_times_s. window_s selects a global span
    for the local network interval when restarting part-way through the clock.
    """
    circuit = dict(ports=ports, branches=branches, heat_capacity_J_m3K=heat_capacity_J_m3K,
                   source=source, tolerance_K=tolerance_K, max_iterations=max_iterations,
                   relaxation=relaxation, initial_flow_m3_s=initial_flow_m3_s, return_nodes=return_nodes, _shut=_shut)
    if flow_times_s is None:
        if window_s is not None:
            raise ValueError("window_s requires flow_times_s")
        return _step(network, power_W, auxiliary_offset, **circuit)

    clock = np.asarray(flow_times_s, float)
    span = np.asarray(network["times_s"], float)
    window = span if window_s is None else np.asarray(window_s, float)
    if (clock.ndim != 1 or len(clock) < 2 or not np.isfinite(clock).all() or clock[0] != 0
            or np.any(np.diff(clock) <= 0) or span.shape != (2,) or window.shape != (2,)
            or span[0] != 0 or not 0 <= window[0] < window[1] <= clock[-1]
            or window[1]-window[0] != span[1] or window_s is None and span[1] != clock[-1]):
        raise ValueError("give increasing flow_times_s spanning the load window")
    start, end = window
    times = [float(start), *clock[(start < clock) & (clock < end)].tolist(), float(end)]
    previous_flow = None
    temperatures = [np.asarray(network["initial_K"], float).tolist()]
    rows, energies, iterations = [], [], []
    factorizations = 0
    peak = 0.
    for left, right in zip(times, times[1:]):
        i = int(clock.searchsorted(left, side="right"))-1
        selected = interval(circuit, i, len(clock)-1, previous_flow)
        trial = dict(network, initial_K=temperatures[-1], times_s=[0., right-left])
        heat, row = _step(trial, power_W, auxiliary_offset, **selected)
        rows.append(dict(row, start_s=left, end_s=right, command_index=i))
        temperatures.append(heat["temperature_K"])
        previous_flow = [q[0] for q in row["network"]["flow_m3_s"]]
        energies.extend(heat["intervals"])
        iterations.extend(heat["iterations"])
        factorizations += heat["factorizations"]
        peak = max(peak, heat["residual_W"])
    heat.update(history_K=temperatures, times_s=[float(t-start) for t in times], intervals=energies,
                iterations=iterations, factorizations=factorizations, residual_W=peak)
    return heat, dict(row, substeps=rows, deposited_J=sum(r["deposited_J"] for r in rows),
                      residuals_K=[e for r in rows for e in r["residuals_K"]])


def _step(network, power_W, auxiliary_offset, *, ports, branches, heat_capacity_J_m3K, return_nodes,
          source, tolerance_K, max_iterations, relaxation, initial_flow_m3_s, _shut):
    """Iterate one backward Euler thermal interval against signed hydraulic flows."""
    if (type(max_iterations) is not int or max_iterations < 1 or not 0 < relaxation <= 1
            or not 0 < tolerance_K < np.inf or len(network["times_s"]) != 2
            or network.get("integrator", "backward_euler") != "backward_euler"
            or network.get("coolant_streams")):
        raise ValueError("give positive controls, relaxation <= 1 and one implicit interval without streams")
    ids = [i for b in branches for i in b["nodes"]]
    tanks = {} if return_nodes is None else return_nodes
    junctions = {b[k] for b in branches for k in ("a", "b")} - {
        name for name, port in ports.items() if "temperature_K" in port}
    if not isinstance(tanks, dict) or set(tanks)-junctions:
        raise ValueError("return_nodes must map mixing junctions to auxiliary nodes")
    ids.extend(tanks.values())
    if (any(type(i) is not int or not auxiliary_offset <= i < len(power_W) for i in ids)
            or len(set(ids)) != len(ids)):
        raise ValueError("give distinct auxiliary nodes for coolant")
    fixed = {int(k) for k in network.get("fixed_K") or {}}
    if any(i in fixed or network.get("capacity_J_K") is None or i >= len(network["capacity_J_K"])
           or not network["capacity_J_K"][i] > 0 for i in tanks.values()):
        raise ValueError("give each return node positive capacity_J_K and no fixed_K")
    dt = network["times_s"][1]
    inertial = any(b.get("inertance_Pa_s2_m3") for b in branches)
    guess = np.asarray(network["initial_K"], float)
    if guess.shape != (len(power_W),):
        raise ValueError("initial_K must span the joint thermal network")
    residuals = []
    for _ in range(max_iterations):
        paths = [_branch(b, guess) for b in branches]
        flow = hydraulic._solve(ports, paths, heat_capacity_J_m3K, 1,
                                dt if inertial else None, initial_flow_m3_s, {}, shut=_shut)
        # Keep physical node numbering for storage, resistance and distributed losses.
        streams, incoming = [], {}
        added = np.zeros(len(power_W))
        for stream in flow["coolant_streams"]:
            nodes = [s["node"] for s in stream["segments"]]
            for s in stream["segments"]:
                added[s["node"]] = s.get("source_W", [0.])[0]
            start, end = stream["junctions"]
            if stream["reverse"][0]:
                nodes.reverse()
                start, end = end, start
            rate = stream["capacity_rate_W_K"][0]
            if rate and end is not None:
                incoming.setdefault(end, []).append((rate, nodes[-1]))
            streams.append((start, dict(nodes=nodes, source=source, capacity_rate_W_K=rate,
                                        inlet_K=stream["inlet_K"][0])))
        mixed = {name: float(sum(g*guess[i] for g, i in feeds)/sum(g for g, _ in feeds))
                 for name, feeds in incoming.items()}
        for start, stream in streams:
            if start is not None and stream["capacity_rate_W_K"]:
                if start not in incoming:
                    raise ValueError("unresolved coolant junction without inflow")
                stream["inlet_K"] = float(guess[tanks[start]]) if start in tanks else mixed[start]
        # A constant-volume mixed return adds one advective balance with the same
        # heat capacity rate as the returning branches, including after reversal.
        returns = {name: dict(nodes=[node], source=source,
                              inlet_K=mixed.get(name, float(guess[node])),
                              capacity_rate_W_K=sum(g for g, _ in incoming.get(name, ())))
                   for name, node in tanks.items()}
        trial = dict(network, coolant_streams=[s for _, s in streams]+list(returns.values()))
        if added.any():
            background = np.asarray(network.get("extra_power_W", np.zeros((1, len(added)))))
            if background.shape != (1, len(added)):
                raise ValueError("give one complete background power vector")
            trial["extra_power_W"] = (background + added).tolist()
        heat = thermal.solve(power_W=power_W, **trial)
        actual = np.asarray(heat["temperature_K"])
        error = float(max(abs(actual[ids]-guess[ids])))
        residuals.append(error)
        if error <= tolerance_K:
            for b in branches:
                if "law" in b:
                    _branch(b, actual)  # Never accept an extrapolated final state.
            # Signed junction leakage from finite mixing iteration and flow balance.
            leakage = {name: sum(g*actual[i] for g, i in feeds)
                       - sum(s["capacity_rate_W_K"]*s["inlet_K"] for start, s in streams if start == name)
                       for name, feeds in incoming.items()}
            tank_report = {}
            for name, stream in returns.items():
                node = tanks[name]
                delta = actual[node]-network["initial_K"][node]
                advected = stream["capacity_rate_W_K"]*(stream["inlet_K"]-actual[node])
                leakage[name] = leakage.get(name, 0.) - advected
                tank_report[name] = dict(node=node, temperature_K=float(actual[node]),
                                         stored_J=float(network["capacity_J_K"][node]*delta),
                                         advected_J=float(advected*dt))
            return heat, dict(network=flow, **({"returns": tank_report} if tanks else {}),
                              streams=trial["coolant_streams"], residuals_K=residuals,
                              junction_residual_W={k: float(v) for k, v in leakage.items()},
                              resistance_Pa_s_m3=[p["resistance_Pa_s_m3"] for p in paths],
                              deposited_J=float(added.sum()*dt))
        guess = guess + relaxation*(actual-guess)
    raise ValueError(f"jacket feedback unresolved after {max_iterations} iterations, mismatch {error} K")


def thermal_loop(network, cooling, auxiliary_offset, *, frame):
    """Couple a nodal thermal network to pressure-driven branches on two clocks."""
    return _loop(network,cooling,auxiliary_offset,frame=frame)


def stream_loop(directory, case, *, revision, source, frame, resume=False, budget=None,
                time_budget_s=None):
    """Commit coupled thermal and hydraulic endpoints without retaining all fields."""
    from .field_store import Journal
    from .frontier_store import _Clock

    timer = _Clock(time_budget_s)
    if (type(resume) is not bool or budget is not None and (type(budget) is not int or budget < 0)
            or set(case) != {"network","cooling","auxiliary_offset","frame"} or case["frame"] != frame):
        raise ValueError("check thermal_loop inputs, frame, resume and interval budget")
    fields = {"temperature_K":dict(path="temperature_K",unit="K",dtype="float64")}
    journal = Journal(directory,fields,frame=frame,source=source,revision=revision,
                      case=dict(analysis="thermal_loop",inputs=case),resume=resume)
    return timer.report(**_loop(**case,journal=journal,budget=budget,timer=timer))


def _loop(network,cooling,auxiliary_offset,*,frame,journal=None,budget=None,timer=None,
          advance=None):
    if advance is None:
        advance = solve
    if not isinstance(frame,str) or not frame.strip():
        raise ValueError("name the network frame")
    if set(network) & {"grid","coolant_streams","generation_history","grid_probes"}:
        raise ValueError("use a nodal network with branch transport given by cooling")
    times = np.asarray(network["times_s"],float)
    n = len(network["initial_K"])
    if (times.ndim != 1 or len(times)<2 or times[0]!=0 or not np.isfinite(times).all()
            or np.any(np.diff(times)<=0) or type(auxiliary_offset) is not int
            or not 0 <= auxiliary_offset < n):
        raise ValueError("give increasing thermal times from zero and a valid auxiliary offset")
    circuit = dict(cooling)
    sealed = circuit.pop("sealed", None)
    tank_state = None
    commands = np.asarray(circuit.pop("flow_times_s",times),float)
    if (commands.ndim != 1 or len(commands)<2 or commands[0]!=0 or commands[-1]!=times[-1]
            or not np.isfinite(commands).all() or np.any(np.diff(commands)<=0)):
        raise ValueError("flow_times_s must span the thermal clock")
    net = dict(network)
    power = net.pop("power_W")
    extra = net.pop("extra_power_W",None)
    if extra is not None and np.shape(extra) != (len(times)-1,n):
        raise ValueError("give extra_power_W per load interval and node")
    def held(value,index):
        if not np.ndim(value):
            return value
        if np.shape(value) != (len(times)-1,):
            raise ValueError("give one bath value per thermal interval")
        return value[index]

    clock = np.union1d(times,commands)
    state = net["initial_K"]
    history = [state]
    previous = None
    rows = []
    keys = ("input_J","stored_J","environment_J","sink_J","imbalance_J")
    totals = dict.fromkeys((*keys,"deposited_J"),0.)
    peak = 0.
    first = 0
    if journal is not None:
        if not journal.count:
            journal.append(dict(time_s=0.,temperature_K=state,totals=totals,residual_W=peak))
        first = journal.count-1
        if first >= len(clock) or journal.time_s != clock[first]:
            raise ValueError("inconsistent thermal loop clock")
        saved = journal.read(first)
        state,previous = saved["temperature_K"],saved.get("flow_m3_s")
        if sealed is not None and first:
            tank_state = saved["step"]["cooling"]["sealed"]
        totals,peak = saved["totals"],saved["residual_W"]
    for i in range(first,len(clock)-1):
        if journal is not None and (budget == i-first or timer.expired()):
            break
        start,end = clock[i:i+2]
        load = int(times.searchsorted(start,side="right"))-1
        cmd = int(commands.searchsorted(start,side="right"))-1
        selected = interval(circuit,cmd,len(commands)-1,previous)
        trial = dict(net,times_s=[0.,float(end-start)],initial_K=state)
        trial["convection"] = [[node,held(h,load),held(air,load)]
                               for node,h,air in net.get("convection",())]
        trial["radiation"] = [[node,eps,area,held(sky,load)]
                              for node,eps,area,sky in net.get("radiation",())]
        if extra is not None:
            trial["extra_power_W"] = [extra[load]]
        if sealed is None:
            heat,fluid = advance(trial,power,auxiliary_offset,**selected)
        else:
            from .sealed_tank import _network_step, _network_window
            tank = dict(sealed)
            for key in ("bath_K", "wall_power_W"):
                if key in tank:
                    tank[key] = held(tank[key], load)
            step = _network_window if "ports_m" in tank else _network_step
            if "tanks" in tank:
                from .chambers import step
                if "trapped_lines" in tank:
                    from . import _trapped_line
                    tank["trapped_lines"] = _trapped_line.interval(
                        tank["trapped_lines"],cmd,len(commands)-1)
            heat,fluid = step(advance, trial, power, auxiliary_offset, selected,
                                       tank, tank_state, end)
            tank_state = fluid["sealed"]
        previous = [q[0] for q in fluid["network"]["flow_m3_s"]]
        state = heat["temperature_K"]
        row = dict(load_index=load,command_index=cmd,thermal=heat,cooling=fluid)
        for key in keys:
            totals[key] += sum(piece[key] for piece in heat["intervals"])
        totals["deposited_J"] += fluid["deposited_J"]
        peak = max(peak,heat["residual_W"])
        if journal is None:
            history.append(state)
            rows.append(row)
        else:
            journal.append(dict(time_s=float(end),temperature_K=state,flow_m3_s=previous,
                                totals=totals,residual_W=peak,step=row))
    if journal is not None and journal.count == len(clock) and hasattr(journal,"materialize"):
        history,rows = journal.materialize()
    elif journal is not None:
        return dict(journal_steps=journal.count,times_s=clock[:journal.count].tolist(),
                    advanced=journal.count-1-first,complete=journal.count==len(clock),
                    temperature_K=state,flow_m3_s=previous,residual_W=peak,totals=totals)
    return dict(frame=frame,source=circuit["source"],times_s=clock.tolist(),
                load_indices=np.searchsorted(clock,times).tolist(),history_K=history,
                temperature_K=history[-1],steps=rows,totals=totals)
