"""Inclined uniform bores with inertial plugs and finite vent stubs."""
from math import isfinite

from ._manifold_slugs import size


def configure(network, config, capacities):
    specs = config["motion"]
    if len(specs) != len(capacities):
        raise ValueError("give motion per jacket or null")
    network["motion"] = []
    for c, spec, gaps in zip(capacities, specs, config["gaps_m3"]):
        if spec is None:
            network["motion"].append(None)
            continue
        if (set(spec)-{"attached"} != {"area_m2", "rise_m", "density_kg_m3", "drag_per_s",
                          "velocity_m_s", "vents"} or (not gaps and "attached" not in spec)
                or len(spec["vents"]) != len(gaps)
                or len(spec["velocity_m_s"]) != max(0,len(gaps)-1)
                or not all(isfinite(x) for x in spec["velocity_m_s"])
                or not 0 < spec["area_m2"] < float("inf")
                or not 0 < spec["density_kg_m3"] < float("inf")
                or not 0 <= spec["drag_per_s"] < float("inf")
                or not abs(spec["rise_m"]) <= c/spec["area_m2"]):
            raise ValueError("check bore, rise, drag, gap vents and detached velocities")
        ids = []
        spare = []
        if "attached" in spec:
            cfg = spec["attached"]
            if (set(cfg) != {"stub_m3","velocity_m_s","admissions"}
                    or not 0 < cfg["stub_m3"] < float("inf")
                    or len(cfg["velocity_m_s"]) != 1+int(bool(gaps))
                    or not all(isfinite(x) for x in cfg["velocity_m_s"])):
                raise ValueError("give entrance stub volumes, attached speeds and admission vents")
            spare = cfg["admissions"]
        intervals = list(gaps)+[(0.,0.)]*len(spare)
        for (a,b), vent in zip(intervals, [*spec["vents"],*spare]):
            if (set(vent) != {"dead_m3", "gas_Pa", "gas_K", "conductance_J_K_s_Pa"}
                    or not all(isfinite(x) and (x>=0 if k=="conductance_J_K_s_Pa" else x>0) for k,x in vent.items())):
                raise ValueError("each vent needs a nonnegative conductance, dead volume and gas state")
            ids.append(len(network["nodes"]))
            network["nodes"].append(dict(vent, volume_m3=b-a+vent["dead_m3"]))
            network["conductance"].append(vent["conductance_J_K_s_Pa"])
            network["plenum"]["volume_m3"] -= b-a
        state = dict(spec, ids=ids, velocity_m_s=list(spec["velocity_m_s"]))
        if "attached" in spec:
            state["attached"] = dict(cfg, admissions=ids[len(gaps):])
            state["ids"] = ids[:len(gaps)]
        del state["vents"]
        network["motion"].append(state)


def setup(network, columns, capacities, taps, D, n):
    """Prescribe gas volume incidence and potential gradients in volume coordinates."""
    import numpy as np

    total = D.shape[1]
    head, slope = np.zeros(total), np.zeros(total)
    mass, drag, velocity = [], [], []
    branches = []
    boundaries = []
    for j, spec in enumerate(network.get("motion", [])):
        if not spec or not spec["ids"]:
            continue
        ids = spec["ids"]
        c = capacities[j]
        area = spec["area_m2"]
        rho = spec["density_kg_m3"]
        grad = rho*9.80665*spec["rise_m"]/c
        for i in range(2):
            idx = int(taps[j,i].argmax())
            D[-1,idx] = 0.
            D[2+ids[-i],idx] = -1.
            slope[idx] = (1-2*i)*grad
            head[idx] = i*grad*c+slope[idx]*size(columns[j][i])
        for k, ((_,part), v) in enumerate(zip(network["islands"][j], spec["velocity_m_s"])):
            idx = n+len(mass)
            volume = size(part)
            mass.append(rho*volume/area**2)
            drag.append(mass[-1]*spec["drag_per_s"])
            velocity.append(v*area)
            branches.append(j)
            head[idx] = grad*volume
            D[2+ids[k],idx] = 1.
            D[2+ids[k+1],idx] = -1.
        for k, node in enumerate(ids):
            cell = network["nodes"][node]
            boundaries.append((j, k, D[2+node], cell["volume_m3"]-cell["dead_m3"]))
    return head, slope, np.array(mass), np.array(drag), np.array(velocity), branches, boundaries


def contacts(ids, islands, gaps):
    """Coalesce internal islands from right to left before attaching either end."""
    events = []
    for k in sorted(gaps):
        if k == 0:
            events.append(dict(event="join" if islands else "fill", end=0))
        elif k == len(ids)-1:
            events.append(dict(event="join", end=1))
        else:
            events.append(dict(event="merge", index=k))
    return sorted(events, key=lambda e: -e.get("index",0))


def collide(spec, islands, gaps):
    """Group simultaneous contacts, conserving axial momentum for free mergers."""
    speeds = spec["velocity_m_s"]
    ids = spec["ids"]
    rho = spec["density_kg_m3"]
    members = []
    new_speeds = []
    lost = 0.
    spec["support_impulse_N_s"] = 0.
    for k in range(len(ids)):
        if k and (k not in gaps or k == len(ids)-1):
            free = k not in gaps and members[0] not in gaps
            masses = [rho*size(islands[h][1]) for h in members]
            p = sum(m*speeds[h] for h,m in zip(members,masses))
            u = p/sum(masses) if free else 0.
            if free:
                new_speeds.append(u)
            else:
                spec["support_impulse_N_s"] += p
            lost += .5*sum(m*(speeds[h]-u)**2 for h,m in zip(members,masses))
            members = []
        members.append(k)
    spec["ids"] = [i for k,i in enumerate(ids) if k not in gaps]
    spec["velocity_m_s"] = new_speeds
    return contacts(ids, islands, gaps), lost
