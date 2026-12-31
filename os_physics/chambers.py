"""Reversible layered liquid receivers with isothermal or calorically perfect headspaces."""
import numpy as np
from scipy.optimize import least_squares


def _layer_step(old, volume, dt, feeds, capacity, conductance, top_heat=0.):
    """Moving equal-volume layers. Positive internal flux points upward."""
    count = len(old)
    rate = np.zeros(count)
    rhs = old*volume/count
    rhs[-1] += top_heat/capacity
    matrix = np.eye(count)*(volume/count)
    for layer, q, feed in feeds:
        rate[layer] += q
        if q > 0:
            rhs[layer] += dt*q*feed
        else:
            matrix[layer,layer] -= dt*q
    change = dt*sum(rate)
    matrix += np.eye(count)*(change/count)
    vertical = np.cumsum(rate-rate.mean())[:-1]
    for i, q in enumerate(vertical):
        a,b = (i,i+1) if q >= 0 else (i+1,i)
        matrix[a,a] += dt*abs(q)
        matrix[b,a] -= dt*abs(q)
        mix = dt*conductance/capacity
        matrix[i:i+2,i:i+2] += [[mix,-mix],[-mix,mix]]
    temp = np.linalg.solve(matrix,rhs)
    stored = capacity*(volume*np.mean(temp-old)+change*temp.mean())
    advected = dt*capacity*sum(q*(v if q>0 else temp[l]) for l,q,v in feeds)
    return temp,dict(layers_K=temp.tolist(), upward_m3_s=vertical.tolist(),
                     stored_J=stored, advected_J=advected, imbalance_J=stored-advected-top_heat)


def step(advance, trial, power, offset, circuit, spec, previous, time_s):
    if "reopen_m" not in spec:
        return _step(advance, trial, power, offset, circuit, previous, time_s, **spec)
    from scipy.optimize import brentq
    from .sealed_tank import _combine

    settings = dict(spec)
    band = settings.pop("reopen_m")
    scans = settings.pop("event_scans",1)
    ports = [(name,key,z) for name,t in spec["tanks"].items() for key,z in t["ports_m"].items()]
    if (type(band) not in (float,int) or not 0 < band < np.inf
            or type(scans) is not int or scans < 1
            or any(z+band >= spec["tanks"][name]["roof_m"] or z+band == z for name,_,z in ports)):
        raise ValueError("require positive reopen_m below roofs and positive integer event_scans")
    wet = previous["open_after"] if previous else {
        key: bool(spec["tanks"][name]["level_m"] > z) for name,key,z in ports}
    remaining = trial["times_s"][1]
    start = float(time_s)-remaining
    pieces = []
    while remaining > 0:
        if len(pieces)>=64:
            raise ValueError("too many chamber events, refine the clock")
        initial = previous or spec

        def gaps(row):
            return {key: row["tanks"][name]["level_m"]-z if wet[key]
                    else z+band-row["tanks"][name]["level_m"] for name,key,z in ports}

        def solve(span):
            local = dict(trial,times_s=[0.,float(span)])
            return _step(advance,local,power,offset,circuit,previous,start+span,
                         valves=wet,**settings)

        # All trials restart from the accepted state. The first vanishing
        # margin selects the next event across all receiver elevations.
        last = 0.
        margin = min(gaps(initial).values())
        if margin <= 0:
            raise ValueError("chamber float at unresolved threshold")
        after = dict(wet)
        for j in range(1,scans+1):
            dt = remaining if j==scans else remaining*j/scans
            heat,fluid = solve(dt)
            end = min(gaps(fluid["sealed"]).values())
            if end <= 0:
                def residual(span):
                    if span==last:
                        return margin
                    if span==dt:
                        return end
                    return min(gaps(solve(span)[1]["sealed"]).values())

                dt = brentq(residual,last,dt,xtol=remaining*1e-13)
                if dt <= 0 or remaining-dt == remaining or start+dt == start:
                    raise ValueError("unresolved chamber event time")
                heat,fluid = solve(dt)
                errors = gaps(fluid["sealed"])
                for name,key,_ in ports:
                    tolerance = spec["tanks"][name]["roof_m"]*1e-11
                    if abs(errors[key]) <= tolerance:
                        after[key] = not wet[key]
                    elif errors[key]<0:
                        raise ValueError("missed chamber event, increase event_scans")
                if after == wet:
                    raise ValueError("unresolved chamber event height")
                break
            last,margin = dt,end
        previous = fluid["sealed"]
        previous.update(open_after=after,changed_ports=[k for k in wet if wet[k]!=after[k]])
        pieces.append(dict(start_s=start,end_s=start+dt,thermal=heat,cooling=fluid))
        wet = after
        start += dt
        remaining -= dt
        trial = dict(trial,initial_K=heat["temperature_K"])
        if any(b.get("inertance_Pa_s2_m3") for b in circuit["branches"]):
            circuit = dict(circuit,initial_flow_m3_s=[q[0] for q in fluid["network"]["flow_m3_s"]])
    return _combine(pieces)


def _prime(lines, previous, owners, tanks, wet, dt, positive):
    """Meter into a mixed line vented to the receiving tank's headspace."""
    start = np.zeros(len(tanks))
    end = np.zeros_like(start)
    rows = []
    names = list(tanks)
    for j,line in enumerate(lines):
        if set(line)!={"pickup","receiver","capacity_m3","fill_m3_s","drain_m3_s"}:
            raise ValueError("give a priming pickup, receiver, line capacity and fill/drain rates")
        port,name = line["pickup"],line["receiver"]
        if port not in owners or name not in tanks or owners[port]==names.index(name):
            raise ValueError("connect a pickup to a different receiver")
        b = names.index(name)
        cap = line["capacity_m3"]
        positive(cap,line["fill_m3_s"],line["drain_m3_s"])
        old = previous["priming_lines"][j] if previous else {}
        v = old.get("liquid_m3",0.)
        taken = dt*line["fill_m3_s"] if wet[port] else 0.
        if wet[port]:
            final = min(cap,v+taken)
            sent = max(0.,v+taken-cap)
        else:
            sent = min(v,dt*line["drain_m3_s"])
            final = v-sent
        start[b] += cap-v
        end[b] += cap-final
        rows.append((port,b,v,old.get("temperature_K") or 0.,taken,sent,final,cap-final))
    return start,end,rows


def _weights(count, z, start, end, layer, moving):
    """Fractions of a linear level path spent in each equal-volume layer."""
    if not moving or start == end:
        return [[layer,1.]]
    lo,hi = sorted((start,end))
    cuts = sorted([lo,hi]+[z*count/i for i in range(1,count) if lo < z*count/i < hi])
    return [[min(count-1,int(z*count/((a+b)/2))),(b-a)/(hi-lo)]
            for a,b in zip(cuts,cuts[1:])]


def _fronts(circuit, previous, owners, tanks, wet, positive):
    """Horizontal vented extensions after the permanently flooded nodes."""
    branches = [dict(b) for b in circuit["branches"]]
    fronts = {}
    for j,line in enumerate(branches):
        if "front_m3" not in line:
            continue
        a,b = line["a"],line["b"]
        if (a not in owners or b not in owners or owners[a] == owners[b] or wet[b]
                or sum(b in (r["a"],r["b"]) for r in branches) != 1
                or set(line)-{"pump","front_m3"} != {"a","b","nodes","resistance_Pa_s_m3"}):
            raise ValueError("use a resistive tank branch to a dedicated dry spill port")
        cap = line.pop("front_m3")
        positive(cap,line["resistance_Pa_s_m3"])
        saved = previous["fronts"][str(j)] if previous else {}
        z = list(tanks.values())[owners[b]]["ports_m"][b]
        fronts[j] = (owners[b],z,cap,saved.get("liquid_m3",0.),saved.get("temperature_K") or 0.)
    return dict(circuit,branches=branches),fronts


def _step(advance, trial, power, offset, circuit, previous, time_s, *,
          tanks, density_kg_m3, gravity_m_s2, gas_K, gas_links=(), valves=None, gamma=None,
          priming_lines=(), moving_layers=False, trapped_lines=()):
    def positive(*values):
        if any(type(x) not in (int,float,np.float64) or not 0 < x < np.inf for x in values):
            raise ValueError("positive finite chamber data required")

    positive(density_kg_m3, gravity_m_s2, gas_K)
    thermal = gamma is not None
    optional = {"mix_W_K"}
    if thermal:
        positive(gamma)
        if gamma <= 1:
            raise ValueError("gas gamma must exceed one")
        optional.update(("gas_K", "gas_liquid_W_K", "gas_bath_K", "gas_bath_W_K"))
    if not tanks or any(not isinstance(k,str) or not k for k in tanks):
        raise ValueError("name each tank")
    dt = trial["times_s"][1]
    cv = circuit["heat_capacity_J_m3K"]
    hydro = density_kg_m3*gravity_m_s2
    owners, wet, layer, starts = {}, {}, {}, []
    initial, contact, bath, loss = [], [], [], []
    for i,(name,tank) in enumerate(tanks.items()):
        if set(tank)-optional != {"base_m","roof_m","area_m2","level_m",
                                      "gas_Pa","layers_K","ports_m"}:
            raise ValueError("specify tank geometry, pressure, layers and ports")
        state = previous["tanks"][name] if previous else tank
        if thermal:
            initial.append(state.get("gas_K",gas_K))
            positive(initial[-1])
            if ("gas_bath_K" in tank) != ("gas_bath_W_K" in tank):
                raise ValueError("give both gas bath temperature and conductance")
            bath.append(tank.get("gas_bath_K",gas_K))
            positive(bath[-1])
            for field, values in (("gas_liquid_W_K",contact),("gas_bath_W_K",loss)):
                if field in tank:
                    positive(tank[field])
                values.append(tank.get(field,0.))
        h, p = state["level_m"],state["gas_Pa"]
        t = state["layers_K"]
        positive(h,p,tank["area_m2"],tank["roof_m"],*t)
        if (not t or h >= tank["roof_m"] or not np.isfinite(tank["base_m"])
                or not 0 <= tank.get("mix_W_K",0) < np.inf or not tank["ports_m"]):
            raise ValueError("give liquid layers, mixing and space above the liquid")
        for port,z in tank["ports_m"].items():
            if (port in owners or port in circuit["ports"] or not 0 <= z < tank["roof_m"]):
                raise ValueError("require unique ports with heights below roof")
            owners[port] = i
            wet[port] = bool(h > z) if valves is None else valves[port]
            layer[port] = min(len(t)-1,int(z/h*len(t)))
        starts.append((tank["area_m2"],tank["roof_m"],tank["base_m"],h,p,np.array(t,float)))
    area,roof,base,h0,p0 = np.array([r[:5] for r in starts]).T
    old = [r[-1] for r in starts]
    total = area*roof
    if type(moving_layers) is not bool:
        raise ValueError("give boolean moving_layers")
    circuit,fronts = _fronts(circuit,previous,owners,tanks,wet,positive)
    air0 = np.zeros_like(h0)
    air1 = air0.copy()
    gas0 = p0*area*(roof-h0)
    if priming_lines:
        air0,air1,prime = _prime(priming_lines,previous,owners,tanks,wet,dt,positive)
    for i,_,cap,v,_ in fronts.values():
        air0[i] += cap-v
    gas0 += p0*air0
    if thermal:
        initial = np.array(initial)
        inventory = gas0/initial  # nR, J/K
    ends,shut = [[] for _ in tanks],[]
    for j,b in enumerate(circuit["branches"]):
        for side in ("a","b"):
            port = b[side]
            if port in owners:
                ends[owners[port]].append((port,j,side=="b"))
                if not wet[port] and j not in shut and not (j in fronts and side=="b"):
                    shut.append(j)
    gas = []
    for link in gas_links:
        a,b = link["a"],link["b"]
        if (set(link)!={"a","b","conductance_m3_s"} or a not in owners
                or b not in owners or owners[a]==owners[b]):
            raise ValueError("link distinct headspaces via named gas ports")
        positive(link["conductance_m3_s"])
        gas.append((owners[a],owners[b],0 if wet[a] or wet[b] else link["conductance_m3_s"]))
    connected = {e[0] for row in ends for e in row} | {l[k] for l in gas_links for k in ("a","b")}
    if trapped_lines:
        from . import _trapped_line
        pockets = _trapped_line.prepare(trapped_lines,previous,owners,wet,positive,gamma)
        contacts = {}
        for j,(line,_,state) in enumerate(pockets):
            for k,leg in enumerate(line["legs"]):
                if "wall_node" in leg:
                    node = leg["wall_node"]
                    if not 0 <= node < len(power)-offset:
                        raise ValueError("use auxiliary indices for trapped wall_node")
                    contacts[j,k] = [offset+node,leg["wall_W_K"],state["legs"][k]["temperature_K"]]
        connected.update(leg["port"] for line in trapped_lines for leg in line["legs"])
    if set(owners)!=connected | {line["pickup"] for line in priming_lines}:
        raise ValueError("connect all tank ports")
    if any(v["pressure_Pa"] <= 0 and "temperature_K" in v for v in circuit["ports"].values()):
        raise ValueError("use absolute reservoir pressures at the common datum")

    def evaluate(x):
        h,p,*extra = np.split(x,3 if thermal else 2)
        head = p+hydro*(h+base)
        ports = dict(circuit["ports"])
        weights = {k:_weights(len(old[i]),tanks[name]["ports_m"][k],h0[i],h[i],layer[k],moving_layers)
                   for i,name in enumerate(tanks) for k in tanks[name]["ports_m"]}

        def supply_at(port):
            return sum(guess[owners[port]][l]*w for l,w in weights[port])

        for i,row in enumerate(ends):
            for port,_,_ in row:
                ports[port] = dict(pressure_Pa=float(head[i]),temperature_K=float(supply_at(port)))
        local = list(circuit["branches"])
        closed = list(shut)
        for j,(i,z,cap,v,t) in fronts.items():
            line = local[j]
            spill = p[i]+hydro*(base[i]+z)
            ports[line["b"]] = dict(pressure_Pa=float(spill),temperature_K=float(t or gas_K))
            pump = line.get("pump",{})
            reverse = spill-head[owners[line["a"]]]-pump.get("head_Pa",0.)
            # A reverse step can withdraw at most the starting inventory.
            # Add an explicit throttling resistance to enforce the bound.
            if reverse > 0 and j not in closed:
                if not v:
                    closed.append(j)
                else:
                    r = max(line["resistance_Pa_s_m3"],
                            reverse*dt/v-pump.get("curve_Pa_s2_m6",0.)*v/dt)
                    local[j] = dict(line,resistance_Pa_s_m3=float(r))
        network_trial = trial
        if trapped_lines and contacts:
            network_trial = dict(trial,convection=[*trial.get("convection",()),*contacts.values()])
        heat,fluid = advance(network_trial,power,offset,
                             **dict(circuit,branches=local,ports=ports,_shut=closed))
        end_air = air1.copy()
        front_rows = {}
        feeds = [[] for _ in tanks]
        for i,row in enumerate(ends):
            for port,j,at_b in row:
                q = fluid["network"]["flow_m3_s"][j][0]*(1 if at_b else -1)
                node = circuit["branches"][j]["nodes"][-1 if at_b else 0]
                incoming = heat["temperature_K"][node]
                if j in fronts and at_b:
                    _,z,cap,v,t = fronts[j]
                    net = dt*q
                    taken = max(0.,net)
                    mixed = (v*t+taken*incoming)/(v+taken) if v+taken else 0.
                    sent = max(0.,v+net-cap)
                    liquid = min(cap,max(0.,v+net))
                    if q < 0 and local[j]["resistance_Pa_s_m3"] > circuit["branches"][j]["resistance_Pa_s_m3"]:
                        liquid = 0.
                    end_air[i] += cap-liquid
                    if sent:
                        feeds[i].append((len(old[i])-1,sent/dt,mixed))
                    stored = cv*(liquid*mixed-v*t)
                    r = circuit["branches"][j]["resistance_Pa_s_m3"]
                    name = str(j)
                    network = fluid["network"]
                    source = owners[local[j]["a"]]
                    drive,loss,drag = (dt*network[key][j][0] for key in
                                       ("drive_input_W","drive_loss_W","pump_drag_W"))
                    pressure_work = (p[i]-p[source])*net
                    lift = hydro*(base[i]+z-base[source]-h[source])*net
                    dissipated = dt*network["resistance_heat_W"][j][0]
                    front_rows[name] = dict(liquid_m3=liquid,gas_m3=cap-liquid,
                        gas_draw_m3=v-liquid,fill_fraction=liquid/cap,
                        temperature_K=mixed if liquid else None,delivered_m3=sent,
                        branch_m3=net,stored_J=stored,spill_height_m=z,
                        drive_input_J=drive,drive_loss_J=loss,pump_drag_J=drag,
                        end_pressure_work_J=pressure_work,end_lift_J=lift,
                        spill_drop_J=hydro*(z-h[i])*sent,
                        mechanical_residual_J=drive-loss-drag-pressure_work-lift-dissipated,
                        resistance_J=dt*q*q*r,
                        throttle_J=dt*q*q*(local[j]["resistance_Pa_s_m3"]-r),
                        volume_error_m3=liquid-v-net+sent,
                        imbalance_J=stored-cv*(taken*incoming+min(0.,net)*t-sent*mixed))
                else:
                    feeds[i].extend((l,q*w,incoming) for l,w in weights[port])
        if priming_lines:
            reports = []
            for port,b,v,t,taken,sent,liquid,air in prime:
                a = owners[port]
                supply = supply_at(port)
                mixed = (v*t+taken*supply)/(v+taken) if v+taken else 0.
                if taken:
                    feeds[a].extend((l,-w*taken/dt,supply) for l,w in weights[port])
                if sent:
                    feeds[b].append((len(old[b])-1,sent/dt,mixed))
                stored = cv*(liquid*mixed-v*t)
                reports.append(dict(liquid_m3=liquid,gas_m3=air,gas_draw_m3=v-liquid,
                    taken_m3=taken,delivered_m3=sent,temperature_K=mixed if liquid else None,
                    delivered_K=mixed if sent else None,stored_J=stored,
                    imbalance_J=stored-cv*(taken*supply-sent*mixed)))
        if trapped_lines:
            def walls(j):
                return [(heat["temperature_K"][contacts[j,k][0]],contacts[j,k][1])
                        if (j,k) in contacts else (0.,0.) for k in range(2)]
            trapped = [_trapped_line.advance(line,head,supply_at,owners,dt,hydro,cv,gamma,walls(j))
                       for j,line in enumerate(pockets)]
            for pocket in trapped:
                for leg in pocket["legs"]:
                    port = leg["port"]
                    feeds[owners[port]].extend((l,-w*leg["flow_m3_s"],leg["temperature_K"])
                                               for l,w in weights[port])
        delta = dt*np.array([sum(q for _,q,_ in row) for row in feeds])
        target = inventory.copy() if thermal else gas0.copy()
        if thermal:
            temp = extra[0]
            enthalpy = []
            gain = np.zeros_like(gas0)
        transfers = []
        for a,b,k in gas:
            pv = dt*k*(p[a]-p[b])
            amount = pv
            if thermal:
                amount /= temp[a if pv >= 0 else b]
                carried = pv*gamma/(gamma-1)
                gain[a] -= carried
                gain[b] += carried
                enthalpy.append(carried)
            target[a] -= amount
            target[b] += amount
            transfers.append(pv)
        volume = (area*(h-h0)-delta)/total
        final = p*area*(roof-h)
        ledgers = [dict(gas_PV_J=value) for value in final]
        if priming_lines or fronts:
            final += p*end_air
            for i,row in enumerate(ledgers):
                row.update(gas_volume_m3=area[i]*(roof[i]-h[i])+end_air[i],gas_PV_J=final[i])
        if thermal:
            # First compress the original mass adiabatically, then mix
            # and exchange heat at the new volume by backward Euler.
            ratio = (area*(roof-h0)+air0)/(area*(roof-h)+end_air) if priming_lines or fronts else (roof-h0)/(roof-h)
            work = gas0*np.expm1((gamma-1)*np.log(ratio))/(gamma-1)
            stored = (final-gas0)/(gamma-1)
            external = dt*loss_array*(bath-temp)
            to_liquid = dt*contact_array*(temp-[row[-1] for row in guess])
            balance = stored-work-gain-external+to_liquid
            mass_error = final/temp-target
            errors = np.r_[volume, mass_error/inventory, balance/gas0]
            for i,row in enumerate(ledgers):
                row.update(gas_K=temp[i], gas_nR_J_K=final[i]/temp[i],
                           gas_capacity_J_K=final[i]/temp[i]/(gamma-1),
                           gas_inventory_error_J_K=mass_error[i], gas_work_in_J=work[i],
                           gas_stored_J=stored[i], gas_enthalpy_in_J=gain[i],
                           gas_bath_in_J=external[i], gas_to_liquid_J=to_liquid[i],
                           gas_imbalance_J=balance[i])
            fluid["sealed"] = dict(gamma=gamma,gas_transfer_enthalpy_J=enthalpy)
        else:
            errors = np.r_[volume,(final-target)/gas0]
            for row,error in zip(ledgers,errors[len(tanks):]*gas0):
                row["gas_error_J"] = error
            fluid["sealed"] = dict(gas_K=gas_K)
        if priming_lines:
            fluid["sealed"]["priming_lines"] = reports
        if trapped_lines:
            fluid["sealed"]["trapped_lines"] = trapped
        if fronts:
            fluid["sealed"]["fronts"] = front_rows
            fluid["sealed"]["blocked_branches"] = closed
        if moving_layers:
            fluid["sealed"]["port_layer_weights"] = weights
        if priming_lines or fronts:
            # Straight path for the two moving boundaries. The mean pressure
            # tends to p0 as the net volume change tends to zero.
            v0 = area*(roof-h0)+air0
            tank_change = area*(h-h0)
            line_change = air0-end_air
            dv = tank_change+line_change
            integral = work if thermal else -gas0*np.log1p(-dv/v0)
            mean = np.divide(integral,dv,out=p0.copy(),where=abs(dv)>1.e-8*v0)
            for i,row in enumerate(ledgers):
                row.update(gas_boundary_J=integral[i],tank_boundary_J=mean[i]*tank_change[i],
                           line_boundary_J=mean[i]*line_change[i],
                           boundary_residual_J=integral[i]-mean[i]*dv[i])
        return errors,heat,fluid,feeds,transfers,ledgers

    x = np.r_[h0,p0,initial]
    scale = np.r_[roof,p0,initial]
    upper = np.r_[roof,np.full(len(x)-len(roof),np.inf)]
    if thermal:
        loss_array,contact_array = np.array(loss),np.array(contact)
    guess = old
    for iteration in range(1,circuit.get("max_iterations",50)+1):
        fit = least_squares(lambda x: evaluate(x)[0], x, bounds=(0,upper),
                            x_scale=scale,gtol=1e-14,ftol=1e-14,xtol=1e-14)
        x = fit.x
        h,p,*extra = np.split(x,3 if thermal else 2)
        errors,heat,fluid,feeds,transfers,ledgers = evaluate(x)
        if max(abs(errors))>1e-11 or np.any(h<=0) or np.any(h>=roof) or np.any(p<=0):
            raise ValueError("chamber inventory unresolved, refine the clock")
        updated,results = [],{}
        residual = 0.
        for i,(name,tank) in enumerate(tanks.items()):
            temp,row = _layer_step(old[i],area[i]*h0[i],dt,feeds[i],cv,
                                   tank.get("mix_W_K",0.),ledgers[i].get("gas_to_liquid_J",0.))
            if thermal and (not np.isfinite(temp).all() or np.any(temp<=0)):
                raise ValueError("layer exchange unresolved, refine the clock")
            residual = max(residual,max(abs(temp-guess[i])))
            updated.append(temp)
            supply = cv*dt*sum(min(q,0)*(temp[l]-guess[i][l]) for l,q,_ in feeds[i])
            results[name] = dict(row, **ledgers[i], level_m=h[i], gas_Pa=p[i],
                head_Pa=p[i]+hydro*(base[i]+h[i]), volume_error_m3=errors[i]*total[i],
                supply_error_J=supply,
                static_Pa={k:p[i]+hydro*max(h[i]-z,0.) for k,z in tank["ports_m"].items()})
        if trapped_lines:
            for (j,k),contact in contacts.items():
                leg = fluid["sealed"]["trapped_lines"][j]["legs"][k]
                error = leg["temperature_K"]-contact[2]
                leg.update(wall_node=contact[0]-offset,wall_coupling_error_J=dt*contact[1]*error)
                residual = max(residual,abs(error))
                contact[2] += circuit.get("relaxation",1.)*error
        if residual <= circuit["tolerance_K"]:
            if trapped_lines:
                for line in trapped_lines:
                    for leg in line["legs"]:
                        port = leg["port"]
                        i = owners[port]
                        if h[i] <= list(tanks.values())[i]["ports_m"][port]:
                            raise ValueError("trapped line port uncovered")
            if any(h[i] >= z or h0[i] >= z for i,z,*_ in fronts.values()):
                raise ValueError("spill port submerged, raise outlet")
            fluid["sealed"].update(time_s=time_s,tanks=results,
                gas_transfer_PV_J=transfers,wet=wet,isolated_branches=shut,
                port_layers=layer,iterations=iteration,residual_K=residual)
            return heat,fluid
        guess = [a+circuit.get("relaxation",1.)*(b-a) for a,b in zip(guess,updated)]
    raise ValueError("layered receiver temperature unresolved")
