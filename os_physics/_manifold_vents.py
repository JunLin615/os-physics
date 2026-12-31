"""Finite gas plenums and direction-selected liquid check valves on exposed headers."""
from math import fsum

import numpy as np
from scipy.integrate import solve_ivp


def initial(vents, count, commands):
    if len(vents) != count or any(
            set(v) != {"clearance_m3", "gas_Pa", "gas_K", "conductance_J_K_s_Pa"}
            or not all(0 < x < np.inf for x in v.values()) for v in vents):
        raise ValueError("give one positive clearance, pressure, temperature and gas conductance per vent")
    if any(c.get("vent_mode") not in ("drain", "refill", "hold") for c in commands):
        raise ValueError("select drain, refill or hold for the exposed interval of each command")
    return [dict(v) for v in vents]


def stroke(tanks, vents, dry, pump, g, header, gamma, duration, gaps, capacities, mode):
    """Integrate each front, nR transfer, advected enthalpy, wall heat and piston work."""
    wet = 1-dry
    a, b = tanks[dry], tanks[wet]
    n = len(g)
    sign = {"drain": -1, "refill": 1, "hold": 0}[mode]
    spill = np.array([sign > 0 and not x for x in gaps])
    room = a["immerse_m3"]-a["liquid_m3"]
    conductance = np.array(g)
    if sign < 0:
        conductance[np.equal(gaps, capacities)] = 0.
    elif room <= 0:
        conductance[spill] = 0.
    slope = b["hydro_Pa_m"]/b["area_m2"]
    gravity = b["hydro_Pa_m"]*b["base_m"]+slope*b["liquid_m3"]
    heads = [x["gas_Pa"] for x in tanks]
    heads[wet] += gravity+pump[wet]
    if min(heads) <= 0:
        raise ValueError("nonpositive tank head")
    volumes = np.array([x["capacity_m3"]-x["liquid_m3"] for x in tanks]
                       + [v["clearance_m3"]+x for v, x in zip(vents, gaps)])
    pv = volumes*np.array([x["gas_Pa"] for x in tanks+vents])
    nr = pv/np.array([x["gas_K"] for x in tanks+vents])
    rates = np.array([v["conductance_J_K_s_Pa"] for v in vents])
    walls = np.array([x.get("wall_K", 0.) for x in tanks])
    ua = np.array([x.get("gas_wall_W_K", 0.) for x in tanks])
    cw = np.array([x.get("wall_capacity_J_K", 1.) for x in tanks])

    def displacement(q):
        dv = np.empty(n+2)
        dv[wet], dv[dry] = q.sum(), -q[spill].sum()
        dv[2:] = np.where(spill, 0., -q)
        return dv

    def state(y):
        q, work, heat, change, energy, _ = np.split(y, [n, 2*n+2, 2*n+4, 3*n+4, 4*n+4])
        z = volumes+displacement(q)
        mass = nr.copy()
        mass[dry] -= change.sum()
        mass[2:] += change
        gain = work.copy()
        gain[:2] += heat
        gain[dry] -= energy.sum()
        gain[2:] += energy
        u = pv+(gamma-1)*gain
        return z, u/z, u/mass, heat

    def flow(y, p):
        h = p[wet]+gravity+pump[wet]-slope*y[:n].sum()
        drive = sign*(h-np.where(spill, p[dry], p[2:]))
        # Common header pressure drop. Removing blocked legs raises the drop.
        active = conductance.copy()
        while True:
            drop = header*(active@drive)/(1+header*active.sum())
            blocked = (active > 0) & (drive < drop)
            if not blocked.any():
                return sign*active*(drive-drop)
            active[blocked] = 0.

    def rhs(_, y):
        _, p, temp, heat = state(y)
        q = flow(y, p)
        change = rates*(p[dry]-p[2:])
        energy = gamma/(gamma-1)*change*np.where(change > 0, temp[dry], temp[2:])
        loss = header*q.sum()**2 + (q*q/np.where(conductance, conductance, 1.)).sum()
        return np.concatenate((q, -p*displacement(q), ua*(walls-heat/cw-temp[:2]),
                               change, energy, [loss]))

    events = []
    def stop(fn):
        fn.terminal = True
        fn.direction = -1
        events.append(fn)

    if sign > 0:
        stop(lambda _, y: b["liquid_m3"]-b["expose_m3"]-y[:n].sum())
        if room > 0 and spill.any():
            stop(lambda _, y: room-y[:n][spill].sum())
    for i, x in enumerate(gaps):
        if sign > 0 and x:
            stop(lambda _, y, i=i: gaps[i]-y[i])
        if sign < 0 and x < capacities[i]:
            stop(lambda _, y, i=i: capacities[i]-gaps[i]+y[i])

    size = min(capacities)
    scale = size*max(heads)
    atol = [size]*n+[scale]*(n+4)+[min(nr)]*n+[scale]*(n+1)
    sol = solve_ivp(rhs, (0., duration), np.zeros(len(atol)), method="Radau",
                    events=events, dense_output=True, rtol=1e-10, atol=np.array(atol)*1e-13)
    y = sol.y[:, -1]
    z, p, temp, heat = state(y)
    dv = displacement(y[:n])
    if (not sol.success or not np.all((z > 0) & (p > 0) & (temp > 0))
            or (sign > 0 and len(sol.t_events[0]))
            or b["liquid_m3"]-dv[wet] <= b["expose_m3"]):
        raise ValueError("unresolved finite vent state or second exposed tank")
    meters = []
    for i, x in enumerate(tanks+vents):
        x.update(gas_Pa=float(p[i]), gas_K=float(temp[i]))
        if i < 2:
            if ua[i]:
                x["wall_K"] -= float(heat[i]/cw[i])
            grav = dv[i]*(gravity-.5*slope*dv[i]) if i == wet else 0.
            work = y[n+i]
            meters.append(dict(gravity_out_J=grav, gas_work_in_J=work, pump_work_J=pump[i]*dv[i],
                               head_work_J=pump[i]*dv[i]+grav-work))
    stored = (p*z-pv)/(gamma-1)
    inventory = p*z/temp-nr
    audit = dict(connected_ends=[dry], event=None, vent_mode=mode,
                 stored_J=stored.tolist(), wall_in_J=heat.tolist(),
                 gas_nR_in_J_K=inventory.tolist(), inventory_error_J_K=fsum(inventory),
                 vent_enthalpy_in_J=y[-n-1:-1].tolist(), piston_work_in_J=y[n:2*n+2].tolist(),
                 energy_error_J=fsum(stored)-fsum(y[n:2*n+4]))
    # Independent quadrature on the actual, generally nonproportional branch paths.
    nodes, weights = np.polynomial.legendre.leggauss(6)
    losses = np.zeros(n+1)
    for lo, hi in zip(sol.t, sol.t[1:]):
        for node, weight in zip(nodes, weights):
            trial = sol.sol(lo+(hi-lo)*.5*(1+node))
            q = flow(trial, state(trial)[1])
            losses += .5*(hi-lo)*weight*np.array([header*q.sum()**2,
                            *(q*q/np.where(conductance, conductance, 1.))])
    flows = [[float(v), -float(v)] if not wet else [-float(v), float(v)] for v in y[:n]]
    return (float(sol.t[-1]), flows, sol.sol, float(y[-1]), heads, meters, audit,
            float(losses[0]), losses[1:].tolist())
