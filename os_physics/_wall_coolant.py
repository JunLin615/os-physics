"""Ordered, well-mixed cells coupled implicitly to P1 wall triangles."""
from graphlib import CycleError, TopologicalSorter

import numpy as np
from scipy.sparse import csr_matrix, vstack

from . import assembly


def _schedule(value, count, name, zero=False):
    values = value if isinstance(value, list) else [value]*(count or 1)
    if ((isinstance(value, list) and count is None) or len(values) != (count or 1)
            or any(type(v) not in (int, float) or not (0 < v < np.inf or (zero and v == 0))
                   for v in values)):
        raise ValueError(f"give coolant {name} constant or per transient interval, "
                         + ("nonnegative" if zero else "positive"))
    return values


def _directions(stream, count):
    value = stream.get("reverse", False)
    values = value if isinstance(value, list) else [value]*(count or 1)
    if ((isinstance(value, list) and count is None) or len(values) != (count or 1)
            or any(type(v) is not bool for v in values)):
        raise ValueError("give coolant reverse as a boolean or one per transient interval")
    return values


def prepare(x, cells, streams, count):
    exterior = assembly._patch_reader(x, cells)
    records = []
    for stream in streams:
        if set(stream)-{"reverse", "junctions", "axial_W_K"} != {"capacity_rate_W_K", "inlet_K", "segments"} or not stream["segments"]:
            raise ValueError("give coolant capacity_rate_W_K, inlet_K and ordered segments")
        rates = _schedule(stream["capacity_rate_W_K"], count, "capacity_rate_W_K", zero=True)
        inlets = _schedule(stream["inlet_K"], count, "inlet_K")
        segments = []
        for segment in stream["segments"]:
            keys = set(segment)-{"faces", "h_W_m2K"}
            if not {"faces", "h_W_m2K"} <= set(segment) or (keys and (
                    keys != {"capacity_J_K", "initial_K"} or count is None)):
                raise ValueError("give coolant faces and h_W_m2K, optional transient capacity_J_K and initial_K")
            if not keys and 0 in rates:
                raise ValueError("stopped flow requires capacity_J_K and initial_K for each segment")
            capacity = _schedule(segment["capacity_J_K"], None, "capacity_J_K")[0] if keys else 0.
            initial = _schedule(segment["initial_K"], None, "initial_K")[0] if keys else 0.
            h = _schedule(segment["h_W_m2K"], count, "h_W_m2K")
            R, w, _, area = assembly._bath(x, exterior, 1, segment["faces"], 1., inlets[0])
            segments.append((R, w, area, h, capacity, initial))
        ends = stream.get("junctions", [None, None])
        if (not isinstance(ends, list) or len(ends) != 2 or any(
                v is not None and (not isinstance(v, str) or not v) for v in ends)):
            raise ValueError("give two coolant junction names or null for reservoirs")
        links = stream.get("axial_W_K", [0.]*(len(segments)-1))
        if not isinstance(links, list) or len(links) != len(segments)-1:
            raise ValueError("give one axial_W_K conductance between each adjacent pair")
        axial = [_schedule(g, None, "axial_W_K", zero=True)[0] for g in links]
        records.append((rates, inlets, segments, _directions(stream, count), ends, axial))
    return records


def _routes(records, interval):
    """Check continuity and identify upstream outlets at each internal node."""
    feeds, draws = {}, {}
    rates = [row[0][interval] for row in records]
    for i, (_, _, _, reverse, ends, _) in enumerate(records):
        if not rates[i]:
            continue
        a, b = ends[::-1] if reverse[interval] else ends
        if a is not None:
            draws.setdefault(a, []).append(i)
        if b is not None:
            feeds.setdefault(b, []).append(i)
    routes = {i: [] for i in range(len(records))}
    for node in feeds.keys() | draws.keys():
        sources = feeds.get(node, [])
        sinks = draws.get(node, [])
        total = sum(rates[i] for i in sources)
        if not np.isclose(total, sum(rates[i] for i in sinks), rtol=1e-9, atol=0.):
            raise ValueError(f"unbalanced coolant capacity rates at {node}")
        for i in sinks:
            routes[i] = sources
    return routes


def _fluid_block(rows, rate, axial):
    """Mixed cells ordered by flow, with insulating axial end conditions."""
    matrix = np.diag([rate+w.sum()+storage for w, _, storage, _ in rows])
    for i, g in enumerate(axial):
        matrix[i, i] += g
        matrix[i+1, i+1] += g
        matrix[i+1, i] -= rate+g
        matrix[i, i+1] -= g
    return matrix


def _branch(record, interval, dt, previous, width):
    """Each cell temperature is gain*inlet + offset + trace @ T_wall."""
    rates, _, segments, directions, _, links = record
    reverse = directions[interval]
    axial = links[::-1] if reverse else links
    rate = rates[interval]
    walls, rows = [], []
    indices = range(len(segments))
    for j in reversed(indices) if reverse else indices:
        R, weights, area, h, capacity, initial = segments[j]
        old = initial if previous is None else previous["segments"][j]["outlet_K"]
        storage = capacity/dt if capacity else 0.
        walls.append(R*h[interval])
        rows.append((weights*h[interval], area, storage, old))

    if any(axial):
        system = _fluid_block(rows, rate, axial)
        response = np.linalg.solve(system, np.eye(len(rows)))
        gains = rate*response[:, 0]
        offsets = response @ [storage*old for _, _, storage, old in rows]
        traces = csr_matrix(response) @ vstack([csr_matrix(row[0]) for row in rows])
        maps = [(g, c, traces.getrow(i)) for i, (g, c) in enumerate(zip(gains, offsets))]
    else:
        # Forward substitution avoids a dense solve for advection-only channels.
        maps = []
        gain, offset, trace = 1., 0., csr_matrix((1, width))
        for w, _, storage, old in rows:
            denom = rate+w.sum()+storage
            gain *= rate/denom
            offset = (rate*offset+storage*old)/denom
            trace = (rate*trace+csr_matrix(w))/denom
            maps.append((gain, offset, trace))
    return walls, rows, maps, axial


def _loop_inlets(records, routes, interval, branches):
    """Close the simultaneous affine equations for all stream inlets."""
    n = len(records)
    mix = np.zeros((n, n))
    fixed = np.zeros(n)
    for i in range(n):
        if routes[i]:
            incoming = [records[j][0][interval] for j in routes[i]]
            mix[i, routes[i]] = np.asarray(incoming)/sum(incoming)
        else:
            fixed[i] = records[i][1][interval]
    gains, offsets, traces = zip(*(maps[-1] for _, _, maps, _ in branches))
    # T_in = fixed + mix @ (gains*T_in + offsets + traces @ T_wall)
    system = np.eye(n)-mix*gains
    constants = np.linalg.solve(system, fixed+mix @ offsets)
    maps = csr_matrix(np.linalg.solve(system, mix)) @ vstack(traces)
    return [(constants[i], maps.getrow(i)) for i in range(n)]


def eliminate(records, interval, dt, previous, H, supply):
    """Each outlet equals offset + trace @ T. Carry this affine map downstream."""
    reports = [None]*len(records)
    outlets = {}
    routes = _routes(records, interval)
    branches = [_branch(record, interval, dt, None if previous is None else previous[i], H.shape[0])
                for i, record in enumerate(records)]
    loop = None
    try:
        order = list(TopologicalSorter(routes).static_order())
    except CycleError:
        order = range(len(records))
        loop = _loop_inlets(records, routes, interval, branches)
    for i in order:
        rates, inlets, _, directions, _, _ = records[i]
        offset = inlets[interval]
        trace = csr_matrix((1, H.shape[0]))
        if loop is not None:
            offset, trace = loop[i]
        elif routes[i]:
            incoming = sum(records[j][0][interval] for j in routes[i])
            offset = 0.
            for j in routes[i]:
                fraction = records[j][0][interval]/incoming
                offset += fraction*outlets[j][0]
                trace = trace + fraction*outlets[j][1]
        walls, rows, maps, axial = branches[i]
        for wall, (w, _, _, _), (gain, shift, weights) in zip(walls, rows, maps):
            cell = shift+gain*offset, weights+gain*trace
            H = H + wall - csr_matrix(w).T @ cell[1]
            supply = supply + w*cell[0]
        outlets[i] = cell
        reports[i] = (rates[interval], (offset, trace), rows, directions[interval], axial)
    return H, supply, reports


def balance(temp, rate, inlet_map, segments, reverse, axial):
    inlet = float(inlet_map[0]+(inlet_map[1] @ temp)[0])
    rows = []
    upstream = inlet
    conductive = any(axial)
    if conductive:
        rhs = np.array([w @ temp + storage*old for w, _, storage, old in segments])
        rhs[0] += rate*inlet
        cells = np.linalg.solve(_fluid_block(segments, rate, axial), rhs)
        outward = np.diff(np.r_[0., -np.diff(cells)*axial, 0.])
    for j, (w, area, storage, old) in enumerate(segments):
        ua = w.sum()
        wall = float(w @ temp/ua)
        rise = (ua*(wall-upstream)+storage*(old-upstream))/(rate+ua+storage)
        if conductive:
            rise = float(cells[j]-upstream)
        outlet = float(upstream+rise)
        if not 0 < outlet < np.inf:
            raise ValueError("check coolant temperature range")
        rows.append(dict(area_m2=area, wall_K=wall, inlet_K=upstream, outlet_K=outlet,
                         heat_out_W=float(rate*rise), wall_out_W=float(ua*(wall-outlet)),
                         storage_W=float(storage*(outlet-old))))
        if conductive:
            rows[-1]["axial_out_W"] = float(outward[j])
        upstream = outlet
    # Keep the material ordering for restart, audit and layer travel.
    if reverse:
        rows.reverse()
    return dict(inlet_K=inlet, outlet_K=upstream, segments=rows, capacity_rate_W_K=rate,
                **({"reverse": True} if reverse else {}),
                heat_out_W=sum(row["heat_out_W"] for row in rows),
                wall_out_W=sum(row["wall_out_W"] for row in rows),
                storage_W=sum(row["storage_W"] for row in rows))


def interval_streams(streams, count, i, previous):
    """Build independent single-step inputs without resetting fluid storage."""
    result = []
    for k, stream in enumerate(streams):
        spec = dict(stream, segments=[])
        if "reverse" in stream:
            spec["reverse"] = _directions(stream, count)[i]
        for key in ("capacity_rate_W_K", "inlet_K"):
            spec[key] = _schedule(stream[key], count, key, zero=key == "capacity_rate_W_K")[i]
        for j, segment in enumerate(stream["segments"]):
            h = _schedule(segment["h_W_m2K"], count, "h_W_m2K")[i]
            item = dict(segment, h_W_m2K=h)
            if previous and "initial_K" in segment:
                item["initial_K"] = previous[k]["segments"][j]["outlet_K"]
            spec["segments"].append(item)
        result.append(spec)
    return result


def resolve(streams, faces, *, holes=False):
    """Replace named layer holes or imported boundary groups with triangles."""
    result = []
    for stream in streams:
        segments = []
        for segment in stream["segments"]:
            item = dict(segment)
            key = tuple(item.pop("face", ()))
            if "faces" in item or key not in faces or (holes and (len(key) != 3 or type(key[1]) is not int)):
                raise ValueError("give a named coolant face on a layer hole or imported body")
            segments.append(dict(item, faces=faces[key]))
        result.append(dict(stream, segments=segments))
    return result
