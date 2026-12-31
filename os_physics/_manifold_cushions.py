"""Two-ended liquid accumulators, through legs and a finite pneumatic manifold."""
from math import fsum

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def initial(config, columns, capacities):
    """Truncate the two liquid columns independently at their specified fronts."""
    plenum = dict(config["plenum"])
    ports = config["ends"]
    if (set(config)-{"return_checks"} != {"plenum", "ends", "tank_conductance_J_K_s_Pa"}
            or set(plenum) != {"volume_m3", "gas_Pa", "gas_K"}
            or not all(0 < x < np.inf for x in plenum.values())
            or len(ports) != len(columns) or not any(ports)):
        raise ValueError("give a finite common plenum and one ends entry per jacket")
    if type(config.get("return_checks", False)) != bool:
        raise ValueError("return_checks must be boolean")
    conductance = list(config["tank_conductance_J_K_s_Pa"])
    if len(conductance) != 2 or any(not 0 <= x < np.inf for x in conductance):
        raise ValueError("give two nonnegative tank gas conductances")
    nodes = []
    for j, pair in enumerate(ports):
        if pair is None:
            continue
        if len(pair) != 2:
            raise ValueError("give two independent jacket ends or null for a full line")
        source = columns[j][0]
        columns[j] = [[], []]
        for i, a in enumerate(pair):
            if (set(a) != {"gas_Pa", "gas_K", "liquid_m3", "conductance_J_K_s_Pa"}
                    or not all(0 < x < np.inf for x in a.values())
                    or a["liquid_m3"] >= capacities[j]/2):
                raise ValueError("each half needs positive liquid and gas volumes, gas state and conductance")
            remaining = a["liquid_m3"]
            for v, temp in (reversed(source) if i else source):
                columns[j][i].append((min(v, remaining), temp))
                remaining -= v
                if remaining <= 0:
                    break
            nodes.append(dict(a, branch=j, end=i, volume_m3=capacities[j]/2-a["liquid_m3"]))
            conductance.append(a["conductance_J_K_s_Pa"])
    return dict(nodes=nodes, plenum=plenum, conductance=conductance)


def stroke(tanks, network, pump, g, header, gamma, duration, slug_state=None):
    """Use one hydraulic unknown per independent column or full through line.

    D maps liquid strokes to increases of gas volume. D.T maps absolute gas
    pressures to driving heads. A shared hydraulic resistance acts on each
    tank's net withdrawal, while each leg can transport in either direction.
    """
    cells = network["nodes"]
    gases = tanks + cells + [network["plenum"]]
    m = len(gases)
    split = {a["branch"] for a in cells if "branch" in a}
    if slug_state is not None:
        from ._manifold_slugs import limits
        columns, capacities = slug_state
        split = {j for j, full in enumerate(network["full"]) if not full}
        boundaries = limits(network, columns, capacities)
    base = len(g) + len(split)
    count = sum(len(a["velocity_m_s"]) for a in network.get("motion", []) if a)
    n = base+count
    D = np.zeros((m, n))
    factor = np.zeros((len(g), n))
    taps = np.zeros((len(g), 2, n))
    k = 0
    cell = 2
    seats = np.zeros(n, dtype=bool)
    for j, conductance in enumerate(g):
        if j in split:
            for i in range(2):
                D[i, k] = 1.
                if slug_state is not None:
                    D[-1, k] = -1.
                    seats[k] = not columns[j][i]
                else:
                    D[cell, k] = -1.
                    cell += 1
                factor[j, k] = 2*conductance
                taps[j, i, k] = 1.
                k += 1
        else:
            D[:2, k] = [1., -1.]
            taps[j, :, k] = D[:2, k]
            factor[j, k] = conductance
            k += 1
    from . import _manifold_inertia as inertia
    head, gradient, mass, drag, q0, branches, extra = inertia.setup(
        network, *(slug_state or (None,None)), taps, D, base)
    if extra:
        boundaries.extend(extra)
    G = factor.sum(axis=0)
    B = D[:2]
    dry = [i for i, a in enumerate(tanks) if not a["wet"]]
    # With both pickups isolated no through leg can conduct. In either
    # orientation its upstream end would have to supply liquid.
    if len(dry) == 2:
        G[np.all(B != 0, axis=0)] = 0.
    if dry:
        G[seats & np.any(B[dry] != 0, axis=0)] = 0.
    from ._manifold_columns import Columns, capture
    attached = Columns(network, columns if slug_state else None, taps, G, head, seats, dry)
    ix = attached.idx
    nd = count+len(ix)
    resistance = .5*header*(B.T@B)
    mobility = {}

    def rates_for(active):
        key = active.tobytes()
        if key not in mobility:
            mobility[key] = np.linalg.solve(np.eye(n)+active[:, None]*resistance,
                                             np.diag(active))
        return mobility[key]
    slope = np.array([a["hydro_Pa_m"]/a["area_m2"] for a in tanks])
    gravity = np.array([a["hydro_Pa_m"]*a["base_m"] for a in tanks])
    liquid = np.array([a["liquid_m3"] for a in tanks])
    gravity += slope*liquid
    volumes = np.array([a["capacity_m3"]-a["liquid_m3"] for a in tanks]
                       + [a["volume_m3"] for a in gases[2:]])
    pv = volumes*np.array([a["gas_Pa"] for a in gases])
    nr = pv/np.array([a["gas_K"] for a in gases])
    rates = np.array(network["conductance"], dtype=float)
    if slug_state is not None:
        for i in dry:
            rates[i] += network["bypass"][i]
    from ._manifold_jets import Lanes
    ports = {i:a for i,a in enumerate(network.get("same_port", []))
             if a and (i in dry or "lane_fraction" in a)}
    lanes = Lanes(ports, taps, tanks)
    from ._manifold_bubbles import Suspension
    bubbles = [Suspension(a, tanks[a["tank"]], ports[a["tank"]], lanes, gamma)
               for a in network.get("bubbles", [])]
    first = n+3*m
    for bubble in bubbles:
        bubble.slice = slice(first, first+len(bubble.y0))
        first = bubble.slice.stop
    shared = {i:a for i,a in ports.items() if "lane_fraction" not in a}

    def vent_rates(q):
        if not ports:
            return rates
        result = rates.copy()
        for i in dry:
            if i not in ports:
                continue
            port = ports[i]
            fraction = min(max(0., -B[i]@q)/port["seal_flow_m3_s"], 1.)
            result[i] -= fraction*network["bypass"][i]
        return result

    walls = np.array([a.get("wall_K", 0.) for a in tanks])
    ua = np.array([a.get("gas_wall_W_K", 0.) for a in tanks])
    cw = np.array([a.get("wall_capacity_J_K", 1.) for a in tanks])
    heads = pv[:2]/volumes[:2]+gravity+pump
    if np.min(heads) <= 0:
        raise ValueError("nonpositive tank head")

    def state(y):
        x, work, heat, change, enthalpy, _ = np.split(y, [n, n+m, n+m+2, n+2*m+1, n+3*m])
        z = volumes+D@x
        mass = nr+np.r_[change, -change.sum()]
        energy = work+np.r_[enthalpy, -enthalpy.sum()]
        energy[:2] += heat
        u = pv+(gamma-1)*energy
        return z, u/z, u/mass, heat

    def drive_head(y,p):
        return D.T@p+B.T@(gravity+pump-slope*(B@y[:n]))-head-gradient*y[:n]

    def flow(y, p, diagnostic=False):
        drive = drive_head(y,p)
        if lanes.items:
            drive += lanes.offset(B@y[:n])
        active = G.copy()
        if len(ix):
            active[ix] = 0.
            fixed = np.zeros(n)
            fixed[ix] = y[-len(ix):]
            drive -= resistance@fixed
        while True:
            mobility_matrix = rates_for(active)
            free_flow = mobility_matrix@drive
            if len(ix):
                free_flow += fixed
            q = free_flow
            if lanes.items:
                q = lanes.solve(q, mobility_matrix)
            # A shared dry nozzle spends rho*v²/2 on the incoming jet.
            # With two exposed tanks the through legs are already closed,
            # so the two scalar corrections are independent.
            drops = np.zeros(2)
            for i,port in shared.items():
                free = -B[i]@q
                if free > 0.:
                    response = mobility_matrix@B[i]
                    coeff = .5*port["density_kg_m3"]/port["area_m2"]**2
                    rate = 2*free/(1+np.sqrt(1+4*coeff*(B[i]@response)*free))
                    if lanes.items:
                        # Nonlinear velocity heads on the opposite wet port
                        # change this shared nozzle's incremental response.
                        root = brentq(lambda d: d-coeff*max(0., -B[i]@lanes.solve(
                            free_flow+response*d,mobility_matrix))**2,
                            0.,coeff*free**2*(1+1e-12))
                        q = lanes.solve(free_flow+response*root,mobility_matrix)
                        drops[i] = root
                        continue
                    drops[i] = coeff*rate**2
                    q += response*drops[i]
            if count:
                q[base:] = y[-nd:][:count]
            if not dry and not seats.any():
                return q
            # Removing a wrong-way leg raises the return backpressure.
            # The remaining checks have the same orientation at that tank.
            blocked = (active > 0) & ((seats & (q < 0)) | np.any(B[dry]*q > 0., axis=0))
            if not blocked.any():
                if diagnostic:
                    # Detect reseating after priming even when q is clipped at zero.
                    # Include seated algebraic legs removed from the active set.
                    free_seats = seats.copy()
                    free_seats[ix] = False
                    q[free_seats] = (G*(drive+B.T@drops-resistance@(q-fixed if len(ix) else q)))[free_seats]
                return q
            active[blocked] = 0.

    def column_forces(x, q, drive):
        net = drive-resistance@q
        if lanes.items:
            net += lanes.offset(B@x)-lanes.coeff*np.abs(q)*q
        for i,port in shared.items():
            net += B[i]*(.5*port["density_kg_m3"]*(max(0.,-B[i]@q)/port["area_m2"])**2)
        return attached.forces(x,q,net)

    def rhs(_, y):
        z, p, temp, heat = state(y)
        q = flow(y, p)
        change = vent_rates(q)*(p[-1]-p[:-1])
        enthalpy = gamma/(gamma-1)*change*np.where(change > 0, temp[-1], temp[:-1])
        # Independent power from the sum of pressure drops, including both headers.
        drive = drive_head(y,p)
        power = q[:base]@drive[:base]+drag@(q[base:]**2)
        acceleration = (drive[base:]-drag*q[base:])/mass
        if len(ix):
            masses, forces = column_forces(y[:n],q,drive)
            acceleration = np.r_[acceleration,forces/masses]
            power -= q[ix]@forces+.5*(attached.r*attached.variable)@q[ix]**3
        dz = D@q
        work = -p*dz
        wall = ua*(walls-heat/cw-temp[:2])
        transport = []
        for bubble in bubbles:
            i = bubble.i
            du = (gamma-1)*(work[i]+wall[i]+enthalpy[i])
            dp = (du-p[i]*dz[i])/z[i]
            dT = (du-temp[i]*change[i])*temp[i]/(p[i]*z[i])
            transport.extend(bubble.rhs(y[bubble.slice], q, B@y[:n], p[i], temp[i], dp, dT))
        return np.concatenate([q, work, wall, change, enthalpy, transport, [power], acceleration])

    # A sealed cushion must survive. Vented slugs instead switch topology.
    margins = np.array([a["liquid_m3"]-a["expose_m3"] for a in tanks]
                       + [a["liquid_m3"] for a in cells if "liquid_m3" in a])

    direction = np.ones(len(margins))
    for i in dry:
        margins[i] = tanks[i]["immerse_m3"]-liquid[i]
        direction[i] = -1.

    def remaining(y):
        return margins-direction*(D[:len(margins)]@y[:n])

    if slug_state is not None and boundaries:
        initial = np.array([v for j, kind, tap, v in boundaries])
        slopes = np.stack([tap if isinstance(kind,int) else tap@taps[j] for j, kind, tap, v in boundaries])
        scales = np.array([capacities[j] for j, kind, tap, v in boundaries])
        opening = (np.abs(initial) <= scales*1e-12) & np.array(
            [kind != "empty" for j, kind, tap, v in boundaries])
        initial[opening] = 0.
        start = np.r_[np.zeros(n),q0,attached.q0]
        initial_flow = flow(start,pv/volumes)
        speed = slopes@initial_flow
        if len(ix):
            masses, forces = column_forces(start[:n],initial_flow,drive_head(start,pv/volumes))
            acceleration = np.zeros(n)
            acceleration[ix] = forces/masses
            acceleration[base:] = (drive_head(start,pv/volumes)[base:]-drag*q0)/mass
            speed = np.where(speed==0,slopes@acceleration,speed)
        if np.any(speed[opening] <= 0):
            raise ValueError("gas admission needs positive opening velocity")

    def limit(t, y):
        value = min(np.min(remaining(y)), np.min(volumes+D@y[:n]))
        if slug_state is not None and boundaries:
            distance = initial+slopes@y[:n]
            if t == 0:
                distance[opening] = scales[opening]
            value = min(value, np.min(distance))
        return value

    limit.terminal = True
    size = min(volumes)
    scale = size*max(heads)
    atol = np.array([size]*n+[scale]*(m+2)+[min(nr)]*(m-1)+[scale]*m)
    initial_state = np.r_[np.zeros(len(atol)), q0, attached.q0]
    for bubble in bubbles:
        initial_state = np.insert(initial_state, bubble.slice.start, bubble.y0)
        atol = np.insert(atol, bubble.slice.start, bubble.scale)
    atol = np.r_[atol, np.maximum(np.abs(initial_state[len(atol):]), size)]
    sol = solve_ivp(rhs, (0., duration), initial_state, method="Radau",
                    events=limit, dense_output=True, rtol=1e-10, atol=atol*1e-13)
    if not sol.success:
        raise ValueError("unresolved two-ended gas network")

    def velocity(t, diagnostic=False):
        y = sol.sol(t)
        return flow(y, state(y)[1], diagnostic)

    # Split at the first resolved reversal, including when another leg keeps
    # the net header flow on the same side of zero.
    end = float(sol.t[-1])
    event = "seal" if sol.status else None
    tolerance = G*max(heads)*1e-12
    tolerance[base:] = np.maximum(np.abs(q0),size)*1e-11
    tolerance[ix] = np.maximum(np.abs(attached.q0),size)*1e-11
    signs = np.zeros(n)
    last = np.zeros(n)
    for t in sol.t:
        q = velocity(t, True)
        active = np.abs(q) > tolerance
        for i in np.flatnonzero(active & (signs*q < 0)):
            root = brentq(lambda s: velocity(s, True)[i], last[i], t, xtol=1e-15)
            if root < end:
                end, event = float(root), "reverse"
        if event == "reverse":
            break
        signs[active] = np.sign(q[active])
        last[active] = t

    for bubble in bubbles:
        i = bubble.i
        for time, sample in zip(sol.t, sol.y.T):
            if time >= end:
                break
            if nr[i]+sample[n+m+2+i] <= bubble.R*sum(sample[bubble.slice][:2]):
                raise ValueError("bubbles exhaust tank headspace within stroke")
    y = sol.sol(end)
    z, p, temp, heat = state(y)
    dv = D@y[:n]
    if (not np.all((z > 0) & (p > 0) & (temp > 0))
            or np.min(remaining(y)) < -size*1e-10):
        raise ValueError("invalid gas cushion state")
    branch_events = []
    closed = [set() for _ in g]
    if slug_state is not None and event == "seal":
        event = "pickup"
        if boundaries:
            distances = initial+slopes@y[:n]
            speeds = slopes@velocity(end)
            for k, (j, kind, tap, _) in enumerate(boundaries):
                if distances[k] <= scales[k]*1e-10 and speeds[k] < 0:
                    event = "front"
                    if isinstance(kind,int):
                        closed[j].add(kind)
                        continue
                    e = dict(branch=j, event=kind)
                    if kind != "fill":
                        e["end"] = int(tap[0] == 0)
                    branch_events.append(e)
    elif event == "seal" and network.get("return_checks") and min(remaining(y)[2:]) > size*1e-10:
        event = "pickup"
    meters = []
    for i, a in enumerate(gases):
        a.update(gas_Pa=float(p[i]), gas_K=float(temp[i]))
        if i < 2:
            if ua[i]:
                a["wall_K"] -= float(heat[i]/cw[i])
            grav = dv[i]*(gravity[i]-.5*slope[i]*dv[i])
            work = y[n+i]
            meters.append(dict(gravity_out_J=grav, gas_work_in_J=work, pump_work_J=pump[i]*dv[i],
                               head_work_J=pump[i]*dv[i]+grav-work))
        elif i < m-1:
            a.update(volume_m3=float(z[i]))
            if "liquid_m3" in a:
                a.update(liquid_m3=float(a["liquid_m3"]-dv[i]))
    if slug_state is not None:
        network["plenum"]["volume_m3"] = float(z[-1])
    stored = (p*z-pv)/(gamma-1)
    inventory = p*z/temp-nr
    audit = dict(event=event, stored_J=stored.tolist(), wall_in_J=heat.tolist(),
                 gas_nR_in_J_K=inventory.tolist(), inventory_error_J_K=fsum(inventory),
                 vent_enthalpy_in_J=y[n+2*m+1:n+3*m].tolist(), piston_work_in_J=y[n:n+m].tolist(),
                 energy_error_J=fsum(stored)-fsum(y[n:n+m+2]))
    if network.get("return_checks"):
        if slug_state is not None:
            audit["branch_events"] = branch_events
            audit["tank_conductance_J_K_s_Pa"] = rates[:2].tolist()
        audit["isolated_pickups"] = dry
        audit["switched_pickups"] = ([i for i in range(2) if remaining(y)[i] <= size*1e-10]
                                     if event in ("pickup", "front") else [])
    nodes, weights = np.polynomial.legendre.leggauss(6)
    losses = np.zeros(n)
    jet_heat, jet_impulse, vent_time = np.zeros((3,2))
    common = np.zeros(2)
    impulse = np.zeros(count)
    column_impulse = np.zeros(len(ix))
    crossing = np.zeros(len(ix))
    for lo, hi in zip(sol.t, sol.t[1:]):
        if lo >= end:
            break
        half = .5*(min(hi, end)-lo)
        for node, weight in zip(nodes, weights):
            t = lo+half*(1+node)
            q = velocity(t)
            for i,port in shared.items():
                rate = max(0., -B[i]@q)
                speed = rate/port["area_m2"]
                momentum = half*weight*port["density_kg_m3"]*rate*speed
                jet_impulse[i] += momentum
                jet_heat[i] += .5*momentum*speed
            if lanes.items:
                sample = sol.sol(t)
                _, pressure, temperature, _ = state(sample)
                lanes.accumulate(half*weight,q,B@sample[:n],pressure,temperature)
            if ports:
                vent_time += half*weight*vent_rates(q)[:2]
            if count:
                sample = sol.sol(t)
                drive = drive_head(sample, state(sample)[1])
                impulse += half*weight*(drive[base:]-drag*q[base:])
            if len(ix):
                sample = sol.sol(t)
                drive = drive_head(sample,state(sample)[1])
                _, forces = column_forces(sample[:n],q,drive)
                column_impulse += half*weight*(forces+attached.r*attached.variable*q[ix]**2)
                crossing += half*weight*.5*attached.r*(2-attached.variable)*abs(q[ix])**3
            losses[:base] += half*weight*q[:base]**2/np.where(G[:base], G[:base], 1.)
            losses[base:] += half*weight*drag*q[base:]**2
            common += half*weight*.5*header*(B@q)**2
    audit.update(header_J=common.tolist(), evaluations=sol.nfev)
    if lanes.items:
        jet_heat += lanes.heat
        jet_impulse += lanes.impact
        audit.update(lanes.report())
    if bubbles:
        audit["bubbles"] = [a.report(y[a.slice], p[a.i], temp[a.i], z[a.i], gamma)
                            for a in bubbles]
    if ports:
        audit.update(same_port_returns=list(ports),jet_heat_J=jet_heat.tolist(),
                     jet_impulse_N_s=jet_impulse.tolist(),
                     tank_conductance_J_K_s_Pa=(vent_time/end).tolist())
    def trajectory(t):
        return taps@sol.sol(t)[:n]
    losses[ix] += crossing
    per_line = (factor > 0)@losses
    loss = float(y[-1-nd])
    if network.get("motion"):
        potential = float(y[:n]@(head+.5*gradient*y[:n]))
        final = velocity(end)[base:]
        kinetic = float(.5*mass@(final**2-q0**2))
        if len(ix):
            kinetic += attached.finish(network,velocity(end),y[:n],column_impulse,audit)
            audit["column_exchange_loss_J"] = crossing.tolist()
        impact = np.zeros(len(g))
        trajectory.moving = [[] for _ in g]
        areas = np.array([network["motion"][j]["area_m2"] for j in branches])
        momentum = mass*areas*final
        reaction = np.zeros(len(g))
        for j,spec in enumerate(network["motion"]):
            if not spec:
                continue
            speeds = []
            for i,b in enumerate(branches):
                if b != j:
                    continue
                speeds.append(float(final[i]/spec["area_m2"]))
                per_line[j] += losses[base+i]
                def path(t, index=base+i):
                    return float(sol.sol(t)[index])
                trajectory.moving[j].append(path)
            spec["velocity_m_s"] = speeds
            if closed[j]:
                islands = network["islands"][j]
                if j in attached.rows:
                    # Reuse the topology event order. Capture itself includes
                    # both variable end masses at this instant.
                    from ._manifold_slugs import size as volume
                    events = inertia.contacts(spec["ids"],islands,closed[j])
                    volumes_now = [volume(col)+d for col,d in zip(columns[j],trajectory(end)[j])]
                    groups = []
                    impact[j] = capture(spec,islands,closed[j],volumes_now,groups=groups)
                    audit.setdefault("capture_groups", []).extend(
                        dict(item, branch=j) for item in groups)
                    spec["ids"] = [node for k,node in enumerate(spec["ids"]) if k not in closed[j]]
                else:
                    events, impact[j] = inertia.collide(spec,islands,closed[j])
                    reaction[j] = spec.pop("support_impulse_N_s")
                branch_events.extend(dict(e, branch=j) for e in events)
            if j in attached.rows:
                ids = attached.rows[j]
                impact[j] += sum(attached.stop_heat[ids])
                reaction[j] += sum((-1)**i*attached.stop_impulse[k] for i,k in enumerate(ids))
        loss += sum(impact)
        per_line += impact
        audit.update(momentum_before_capture_N_s=momentum.tolist(),
                     impulse_error_N_s=((mass*(final-q0)-impulse)*areas).tolist(),
                     impulse_to_support_N_s=reaction.tolist(),
                     branch_potential_J=potential, kinetic_change_J=kinetic-sum(impact),
                     capture_J=impact.tolist(), drag_J=losses[base:].tolist(),
                     stroke_m3=y[base:n].tolist(), preimpact_flow_m3_s=final.tolist())
    return (end, trajectory(end).tolist(), trajectory, float(loss), heads.tolist(), meters,
            audit, fsum(common), per_line.tolist())


def potential(tank):
    """Integrate density times g*z, taking the horizontal jackets at z=0."""
    v, base, area = tank["liquid_m3"], tank["base_m"], tank["area_m2"]
    moment = v*(base+.5*v/area)
    beta = tank.get("expansion_per_K", 0.)
    if beta:
        low = tank["lower_m3"]
        lower = low*(base+.5*low/area)
        ref = tank["density_reference_K"]
        moment -= beta*((tank["lower_K"]-ref)*lower+(tank["upper_K"]-ref)*(moment-lower))
    return tank["hydro_Pa_m"]*moment


def refill(tank, out, new, feed, flux, dt, cv, work, return_layer, stratify, plume=None):
    """Withdraw from the lower layer then deposit all returns at the top."""
    v = tank["liquid_m3"]
    old = potential(tank)
    mixing = 0.
    if "lower_m3" in tank:
        if out:
            stratify(tank, v-out, out, out*feed, 0., cv)
        mixing = return_layer(tank, new, min(0., v-out-new), flux-out*feed, dt, cv, stratify, plume)
    else:
        tank.update(liquid_m3=new, temperature_K=(v*tank["temperature_K"]-flux)/new)
    # Return the difference between frozen hydrostatic work and actual
    # potential release as heat. Include the potential of the correction itself.
    beta = tank.get("expansion_per_K", 0.)
    derivative = -beta*tank["hydro_Pa_m"]*new*(tank["base_m"]+.5*new/tank["area_m2"])
    if cv*new+derivative <= 0:
        raise ValueError("nonpositive effective heat capacity")
    delta = (old-potential(tank)-work+mixing)/(cv*new+derivative)
    for key in ("temperature_K", "upper_K", "lower_K"):
        if key in tank:
            tank[key] += float(delta)
            if not 0 < tank[key] < np.inf:
                raise ValueError("unresolved return temperature")
    tank.update(potential_change_J=potential(tank)-old, advection_heat_J=float(delta*cv*new))
    return mixing
