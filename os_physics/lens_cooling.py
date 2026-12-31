"""Pressure-driven cooling for one implicit mirror and lens time interval."""
import numpy as np

from . import hydraulic, thermal


def interval(circuit, i, count, previous_flow):
    """Select commands on the optical clock and carry only accepted inertia."""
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
          source, tolerance_K, max_iterations=50, relaxation=1., initial_flow_m3_s=None):
    """Iterate one backward Euler thermal interval against signed hydraulic flows."""
    if (type(max_iterations) is not int or max_iterations < 1 or not 0 < relaxation <= 1
            or not 0 < tolerance_K < np.inf or len(network["times_s"]) != 2
            or network.get("integrator", "backward_euler") != "backward_euler"
            or network.get("coolant_streams")):
        raise ValueError("give positive controls, relaxation <= 1 and one implicit interval without streams")
    ids = [i for b in branches for i in b["nodes"]]
    if (any(type(i) is not int or not auxiliary_offset <= i < len(power_W) for i in ids)
            or len(set(ids)) != len(ids)):
        raise ValueError("give distinct auxiliary nodes for coolant")
    dt = network["times_s"][1]
    inertial = any(b.get("inertance_Pa_s2_m3") for b in branches)
    guess = np.asarray(network["initial_K"], float)
    if guess.shape != (len(power_W),):
        raise ValueError("initial_K must span the joint thermal network")
    residuals = []
    for _ in range(max_iterations):
        paths = [_branch(b, guess) for b in branches]
        flow = hydraulic.solve(ports, paths, heat_capacity_J_m3K, intervals=1,
                               dt_s=dt if inertial else None, initial_flow_m3_s=initial_flow_m3_s)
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
        for start, stream in streams:
            if start is not None and stream["capacity_rate_W_K"]:
                if start not in incoming:
                    raise ValueError("unresolved coolant junction without inflow")
                feeds = incoming[start]
                stream["inlet_K"] = float(sum(g*guess[i] for g, i in feeds)/sum(g for g, _ in feeds))
        trial = dict(network, coolant_streams=[s for _, s in streams])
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
            return heat, dict(network=flow, streams=trial["coolant_streams"], residuals_K=residuals,
                              junction_residual_W={k: float(v) for k, v in leakage.items()},
                              resistance_Pa_s_m3=[p["resistance_Pa_s_m3"] for p in paths],
                              deposited_J=float(added.sum()*dt))
        guess = guess + relaxation*(actual-guess)
    raise ValueError(f"jacket feedback unresolved after {max_iterations} iterations, mismatch {error} K")
