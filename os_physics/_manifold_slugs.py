"""Unpartitioned horizontal jackets with all voids open to a common plenum."""
from math import fsum, inf, ulp


def size(part):
    return fsum(v for v, _ in part)


def _cut(source, a, b):
    result = []
    x = 0.
    for v, temp in source:
        width = min(b, x+v)-max(a, x)
        if width > 0:
            result.append((width, temp))
        x += v
    return result


def initial(config, columns, capacities):
    plenum = dict(config["plenum"])
    conductance = list(config["tank_conductance_J_K_s_Pa"])
    gaps = config["gaps_m3"]
    bypass = config.get("float_conductance_J_K_s_Pa", [0., 0.])
    taps = config.get("exposure_taps_m3", [None]*len(columns))
    if (len(bypass) != 2 or not all(0 <= g < inf for g in bypass)
            or len(taps) != len(columns)
            or any(x is not None and not 0 < x < c for x,c in zip(taps,capacities))):
        raise ValueError("give two float conductances and an internal exposure tap or null per line")
    if (set(config)-{"same_port", "motion", "float_conductance_J_K_s_Pa", "exposure_taps_m3"} != {"plenum", "tank_conductance_J_K_s_Pa", "gaps_m3"}
            or set(plenum) != {"volume_m3", "gas_Pa", "gas_K"}
            or not all(0 < x < inf for x in plenum.values())
            or len(conductance) != 2 or not all(0 <= g < inf for g in conductance)
            or len(gaps) != len(columns)):
        raise ValueError("give a finite plenum, two tank conductances and gaps per branch")
    islands = [[] for _ in columns]
    rigid = plenum["volume_m3"]
    for j, (col, c, intervals) in enumerate(zip(columns, capacities, gaps)):
        if not isinstance(intervals, (list, tuple)):
            raise ValueError("give a list of gas intervals per branch")
        if not intervals:
            continue
        source = col[0]
        last = None
        for a, b in intervals:
            # Mesh sums and decimal endpoint inputs can differ by roundoff.
            if abs(c-b) <= 8*ulp(c):
                b = c
            if not 0 <= a < b <= c or last is not None and a <= last:
                raise ValueError("order separated gas gaps inside the branch")
            if last is None:
                col[0] = _cut(source, 0., a)
            else:
                islands[j].append([last, _cut(source, last, a)])
            plenum["volume_m3"] += b-a
            last = b
        col[1] = _cut(source, last, c)[::-1]
    network = dict(plenum=plenum, rigid_m3=rigid, conductance=conductance, islands=islands,
                full=[not a for a in gaps], nodes=[], return_checks=True, command=-1,
                dry=[], bypass=list(bypass), exposure_taps=list(taps))
    if "same_port" in config:
        ports = config["same_port"]
        from ._manifold_jets import validate
        validate(ports, len(columns))
        network["same_port"] = ports
    if "motion" in config:
        from ._manifold_inertia import configure
        configure(network, config, capacities)
    return network


def admit(network, columns, capacities, command, index, tanks):
    """Open taps once at a command or exposure edge. Leave the actual gap to the ODE."""
    dry = [i for i,a in enumerate(tanks) if not a["wet"]]
    expose = bool(dry and not network["dry"])
    network["dry"] = dry
    taps = [None]*len(columns)
    if index != network["command"]:
        taps = command.get("admit_m3", taps)
        network["command"] = index
    if len(taps) != len(columns):
        raise ValueError("give one gas admission coordinate or null per jacket")
    events = []
    for j, (col, x, c) in enumerate(zip(columns, taps, capacities)):
        if expose and network["full"][j] and network["exposure_taps"][j] is not None:
            if x is not None:
                raise ValueError("simultaneous command and exposure admissions")
            x = network["exposure_taps"][j]
        if x is None:
            continue
        spec = network.get("motion") and network["motion"][j]
        if spec:
            cfg = spec.get("attached")
            if not cfg or not cfg["admissions"]:
                raise ValueError("motion admission needs an unused charged stub")
            node = cfg["admissions"].pop(0)
            left = network["full"][j] or x < size(col[0])
            spec["ids"].insert(0 if left else len(spec["ids"]),node)
            v = cfg["velocity_m_s"]
            if network["full"][j]:
                cfg["velocity_m_s"] = [v[0],-v[0]]
            elif left:
                spec["velocity_m_s"].insert(0,v[0])
            else:
                spec["velocity_m_s"].append(-v[1])
        if not 0 < x < c:
            raise ValueError("admit gas strictly inside the jacket")
        if network["full"][j]:
            source = col[0]
            col[:] = [_cut(source, 0., x), _cut(source, x, c)[::-1]]
            network["full"][j] = False
        elif x < size(col[0]):
            network["islands"][j].insert(0, [x, _cut(col[0], x, c)])
            col[0] = _cut(col[0], 0., x)
        elif c-x < size(col[1]):
            start = c-size(col[1])
            network["islands"][j].append([start, _cut(col[1], c-x, c)[::-1]])
            col[1] = _cut(col[1], 0., c-x)
        else:
            raise ValueError("admission requires an attached liquid slug at the tap")
        events.append(dict(branch=j, event="split", position_m3=x))
    return events


def limits(network, columns, capacities):
    """Linear event margins as (branch, kind, signed taps, initial distance)."""
    result = []
    for j, (col, c, fixed) in enumerate(zip(columns, capacities, network["islands"])):
        if network["full"][j]:
            continue
        left, right = map(size, col)
        for i, v in enumerate((left, right)):
            if v:
                result.append((j, "empty", [int(i == 0), int(i == 1)], v))
        if network.get("motion") and network["motion"][j]:
            continue
        if fixed:
            x, part = fixed[-1]
            result.extend([(j, "join", [-1, 0], fixed[0][0]-left),
                           (j, "join", [0, -1], c-x-size(part)-right)])
        else:
            result.append((j, "fill", [-1, -1], c-left-right))
    return result


def settle(network, columns, capacities, branches, events):
    """Capture each newly reached island without stirring the parcels."""
    gap_total = 0.
    for j, (col, c, fixed, branch) in enumerate(zip(columns, capacities, network["islands"], branches)):
        for e in events:
            if e["branch"] != j:
                continue
            if e["event"] == "merge":
                k = e["index"]
                fixed[k-1][1].extend(fixed.pop(k)[1])
            if e["event"] == "empty":
                col[e["end"]] = []
            if e["event"] == "join":
                i = e["end"]
                if fixed:
                    _, part = fixed.pop(-1 if i else 0)
                    col[i].extend(part[::-1] if i else part)
                else:
                    # The other end captured the same island at the same instant.
                    e.update(event="fill")
                    del e["end"]
            if e["event"] == "fill":
                col[0].extend(col[1][::-1])
                col[1] = []
                network["full"][j] = True
        intervals = []
        if not network["full"][j]:
            x = size(col[0])
            for a, part in fixed:
                intervals.append([x, a])
                x = a+size(part)
            intervals.append([x, c-size(col[1])])
        if any(b <= a for a, b in intervals):
            raise ValueError("unresolved gap closure")
        gap = fsum(b-a for a, b in intervals)
        gap_total += gap
        branch.update(gaps_m3=intervals, gas_m3=gap, liquid_m3=c-gap,
                      volume_error_m3=fsum(s["wet_m3"] for s in branch["segments"])-(c-gap))
    pockets = fsum(a["volume_m3"]-a["dead_m3"] for a in network["nodes"])
    return network["plenum"]["volume_m3"]-network["rigid_m3"]+pockets-gap_total
