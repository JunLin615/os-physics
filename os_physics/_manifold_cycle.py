"""Common pressure headers feeding parallel jackets. One gas and hydraulic solve per stroke."""
from copy import deepcopy
from math import expm1, fsum, isclose, isfinite

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import block_diag, csr_matrix

from . import _manifold_slugs, _manifold_cushions, _manifold_vents, _line_gas, _line_wet, line_cycle


def _initial(a,cv):
    segments = a["segments"]
    temperatures = a["station_K"]
    fields = ("station_K","wall_K","wall_capacity_J_K","h_W_m2K")
    extra = set(a)-set(fields)-{"segments","heat_capacity_J_m3K","continuous_wet",
        "resistance_Pa_s_m3","log_resistance_per_K","reference_K"}
    if (extra or not segments or any(len(a[k])!=len(segments) for k in fields)
            or a["heat_capacity_J_m3K"]!=cv or not a["continuous_wet"]
            or not isfinite(a.get("log_resistance_per_K",0.))
            or any(not 0<=h<np.inf for h in a["h_W_m2K"])):
        raise ValueError("give full station data and use common commands and tanks")
    line_cycle._positive(cv,a["resistance_Pa_s_m3"],a.get("reference_K",300.),
                         *temperatures,*a["wall_K"],*a["wall_capacity_J_K"])
    for s in segments:
        line_cycle._positive(s["wall_m2"],s["volume_m3"])
        if not isclose(s["capacity_J_K"],cv*s["volume_m3"],rel_tol=1e-10):
            raise ValueError("inconsistent segment capacity")
    return [[(s["volume_m3"],t) for s,t in zip(segments,temperatures)],[]]


def _static_head(tank):
    """Represent the frozen two-density head by its exact affine law in volume."""
    if "expansion_per_K" not in tank and "density_reference_K" not in tank:
        return
    beta = tank.get("expansion_per_K",0.)
    ref = tank.get("density_reference_K",0.)
    if "lower_m3" not in tank or not 0<beta<np.inf or not 0<ref<np.inf:
        raise ValueError("density correction needs two layers, positive expansion_per_K and density_reference_K")
    low = 1-beta*(tank["lower_K"]-ref)
    high = 1-beta*(tank["upper_K"]-ref)
    line_cycle._positive(low,high)
    depth = tank["lower_m3"]/tank["area_m2"]
    tank["hydro_Pa_m"] *= high
    tank["base_m"] = low/high*(tank["base_m"]+depth)-depth


def _return_layer(tank,new,d,flux,dt,cv,stratify,plume=None):
    """Advance tank advection first, then exchange at fixed post-stroke levels."""
    if "overturn_m3_s" not in tank:
        stratify(tank,new,d,flux,dt,cv)
        return 0.
    # Liquid inflow and withdrawal use the existing finite pickup and top feed.
    stratify(tank,new,d,flux,0.,cv)
    lower = tank["lower_m3"]
    upper = new-lower
    contrast = tank["upper_K"]-tank["lower_K"]
    rate = tank["overturn_m3_s"] if contrast<0 else 0.
    jet = max(-d, 0.)*tank.get("jet_entrainment", 0.)
    if plume is not None:
        jet = plume
        tank["jet_exchange_m3"] = jet
    elif "jet_entrainment" in tank:
        tank["jet_exchange_m3"] = jet
    exchange = rate+tank.get("mix_W_K",0.)/cv
    change = contrast*expm1(-(dt*exchange+jet)*(1/lower+1/upper))
    # Integrate the density anomaly times height over both layers. A uniform
    # temperature correction does not alter this mean-subtracted potential.
    potential = -tank["hydro_Pa_m"]*tank["expansion_per_K"]*lower*upper*change/(2*tank["area_m2"])
    mean = tank["temperature_K"]-potential/(cv*new)
    delta = contrast+change
    tank.update(temperature_K=mean,lower_K=mean-delta*upper/new,
                upper_K=mean+delta*lower/new,overturn_m3=rate*dt,
                mixing_potential_J=potential)
    line_cycle._positive(tank["lower_K"],tank["upper_K"])
    return potential


def _transport(lines,columns,walls,cv,dt,dv,shares,feeds,path,solid,state,k,cuts,
               losses,flows,through,filled,deposit,trajectory=None,two_ended=False,islands=None):
    def clock(j,i,f):
        if f==0 or f==1:
            return f*dt
        if two_ended:
            return brentq(lambda t:trajectory(t)[j,i]/flows[j][i]-f,0.,dt)
        if trajectory is not None:
            return brentq(lambda t:trajectory(t)[j]/trajectory(dt)[j]-f,0.,dt)
        return brentq(lambda t:path[0](t)[i]/dv[i]-f,0.,dt)

    def energy(col):
        return cv*fsum(v*t for part in col for v,t in part)

    if islands is None:
        islands = [[] for _ in lines]
    def inventory(j):
        return energy(columns[j])+cv*fsum(v*t for _, part in islands[j] for v,t in part)
    blocks,rhs,finish = zip(*[
        _line_wet.prepare(col,a["segments"],w,a["wall_capacity_J_K"],a["h_W_m2K"],
                          cv,dt,flow,feeds,is_full,done,lambda i,f:clock(j,i,f),islands[j],
                          trajectory.moving[j] if hasattr(trajectory,"moving") else ())
        for j,(a,col,w,flow,is_full,done) in enumerate(zip(lines,columns,walls,flows,through,filled))])
    x = _line_wet._couple(solid,state,k,dt,block_diag([csr_matrix(m) for m in blocks]),
                           np.concatenate(rhs)+deposit)
    rows = []
    for j,(a,w,accept,solution,f) in enumerate(zip(lines,walls,finish,np.split(x,cuts),shares)):
        old = inventory(j)
        col,flux,heat,exposure = accept(solution)
        columns[j],stations = line_cycle._exchange(col,a["segments"],w,a["wall_capacity_J_K"],
                                                    a["h_W_m2K"],cv,0.)
        for s,m,q,e in zip(stations,a["segments"],heat,exposure):
            s.update(wall_to_liquid_J=q,wet_m2_s=e*m["wall_m2"]/m["volume_m3"])
        if islands[j]:
            x = 0.
            for station, segment in zip(stations,a["segments"]):
                stop = x+segment["volume_m3"]
                v = station["wet_m3"]
                vt = v*(station["liquid_K"] or 0.)
                for start,part in islands[j]:
                    for volume,temp in part:
                        width = max(0., min(stop,start+volume)-max(x,start))
                        v += width
                        vt += width*temp
                        start += volume
                station.update(wet_m3=v,capacity_J_K=cv*v,liquid_K=vt/v if v else None,
                               wet_m2=v/segment["volume_m3"]*segment["wall_m2"])
                x = stop
        change = inventory(j)-old
        rows.append(dict(segments=stations,share=f,port_in_m3=flows[j],
                         port_in_J=[cv*y for y in flux],stored_J=change,resistance_J=losses[j],
                         imbalance_J=change-fsum(heat)-cv*fsum(flux)))
    return rows


def run(lines,solid,loads,max_step,capacity,cuts,journal,budget,*,reservoirs,gamma,commands,
        header_Pa_s_m3=0.,gas_bypass=False,loss_to_liner=None,vents=None,cushions=None,slugs=None):
    from .parallel_cycle import _check_layers, resistance, stratify, tank_feed
    cv = lines[0]["heat_capacity_J_m3K"]
    columns = [_initial(a,cv) for a in lines]
    walls = [list(a["wall_K"]) for a in lines]
    cap = fsum(s["volume_m3"] for a in lines for s in a["segments"])
    tanks = [dict(a) for a in reservoirs]
    if (len(tanks)!=2 or not 0<=header_Pa_s_m3<np.inf or not commands
            or any(a["wet"] is not True or not 0<a["expose_m3"]<a["liquid_m3"]
                   or not 0<a["temperature_K"]<np.inf for a in tanks)):
        raise ValueError("give two submerged tanks, pump commands and nonnegative header resistance")
    if type(gas_bypass)!=bool or (gas_bypass and any(
            not a["expose_m3"]<a["immerse_m3"]<=a["liquid_m3"] for a in tanks)):
        raise ValueError("gas_bypass needs reimmersion above exposure and at or below initial volume")
    capacities = [fsum(s["volume_m3"] for s in a["segments"]) for a in lines]
    gaps = [0.]*len(lines)
    if vents is not None:
        if not gas_bypass:
            raise ValueError("finite vents require gas_bypass")
        vents = _manifold_vents.initial(vents,len(lines),commands)
    mobile = slugs is not None
    if mobile and cushions is not None:
        raise ValueError("choose slugs or sealed cushions")
    dual = cushions is not None or mobile
    state_key = "slugs" if mobile else "cushions"
    if dual:
        if gas_bypass or any(a.get("convective_adjustment") for a in tanks):
            raise ValueError("use slugs or sealed cushions without gas_bypass or instant adjustment")
        if mobile:
            network = _manifold_slugs.initial(slugs,columns,capacities)
            from . import _manifold_bubbles
            _manifold_bubbles.initial(network, tanks)
            for port,tank in zip(network.get("same_port",[]),tanks):
                if port and "lane_fraction" in port and "jet_entrainment" in tank:
                    raise ValueError("lane momentum replaces jet_entrainment")
        else:
            network = _manifold_cushions.initial(cushions,columns,capacities)
            full = [a is None for a in cushions["ends"]]
        if mobile or cushions.get("return_checks"):
            if any(not a["expose_m3"]<a["immerse_m3"]<=a["liquid_m3"] for a in tanks):
                raise ValueError("return checks need a reset level above exposure at or below initial level")
            network["return_checks"] = True
    _check_layers(tanks)
    finite_mixing = any("overturn_m3_s" in a for a in tanks)
    for a in tanks:
        if "jet_entrainment" in a and ("overturn_m3_s" not in a or
                not 0 <= a["jet_entrainment"] < np.inf):
            raise ValueError("jet_entrainment needs nonnegative ratio and finite overturn model")
        if "overturn_m3_s" in a and (not 0<=a["overturn_m3_s"]<np.inf
                or "expansion_per_K" not in a or a.get("convective_adjustment")):
            raise ValueError("finite overturn requires nonnegative overturn_m3_s, density layers and no instant adjustment")
    if loss_to_liner is not None:
        routing = np.asarray(loss_to_liner,dtype=float)
        if (routing.shape!=(len(lines)+1,len(capacity)) or not np.all(routing>=0)
                or any(fsum(row)>1 for row in routing)):
            raise ValueError("loss_to_liner needs header then branch rows of nonnegative liner fractions summing to at most one")
    durations = [c["duration_s"] for c in commands]
    line_cycle._positive(gamma-1,*durations)
    stops = np.cumsum(durations,dtype=float)
    if not isclose(stops[-1],loads[-1],rel_tol=1e-15):
        raise ValueError("pump commands and solid loads must end together")
    stops[-1] = loads[-1]
    state = dict(temperature_K=solid["initial_K"])
    t = 0.
    exposed = False
    sealed = True
    if journal and journal.count:
        last = journal.read(journal.count-1)
        t,state,tanks = last["time_s"],last["solid"],last["reservoirs"]
        columns,walls = last["columns"],last["walls"]
        exposed = any(not a["wet"] for a in tanks)
        if dual:
            network = last[state_key]
            sealed = last["gas_network"]["event"] != "seal"
        if gas_bypass:
            gaps = [b["gas_m3"] for b in last["branches"]]
            if vents is not None:
                vents = [b["vent"] for b in last["branches"]]

    rows = []
    while sealed and (dual or gas_bypass or not exposed) and loads[-1]-t>8*np.spacing(t) and (budget is None or len(rows)<budget):
        k = int(loads.searchsorted(t+8*np.spacing(t),side="right"))-1
        j = int(stops.searchsorted(t+8*np.spacing(t),side="right"))
        cmd = commands[j]
        extra = {"admit_m3"} if mobile else ({"vent_mode"} if vents is not None else set())
        if set(cmd)-extra-{"duration_s","pump_Pa","conductance_fraction"}:
            raise ValueError("use duration_s, pump_Pa and optional conductance_fraction")
        valves = cmd.get("conductance_fraction",[1.]*len(lines))
        if len(valves)!=len(lines) or any(not 0<=f<=1 for f in valves):
            raise ValueError("give one conductance fraction in [0,1] per circuit")
        pump = dict(head_Pa=[None,None],purge=False,pump_Pa=cmd["pump_Pa"])
        _line_gas.validate(tanks,pump)
        g = []
        if mobile:
            splits = _manifold_slugs.admit(network,columns,capacities,cmd,j,tanks)
            full = network["full"]
        for idx,(a,col,f) in enumerate(zip(lines,columns,valves)):
            if mobile:
                col = [col[0]+[p for _,part in network["islands"][idx] for p in part],col[1]]
            r,_ = resistance([a["resistance_Pa_s_m3"]],col,tanks,dict(
                slope=a.get("log_resistance_per_K",0.),reference=a.get("reference_K",300.)))
            g.append(f/r[0])
        previous = [dict(a) for a in tanks]
        dry = next((i for i,a in enumerate(tanks) if not a["wet"]),None)
        if dual:
            # Each isolated pickup retains a separate submerged return.
            dry = None
        limits = [a["liquid_m3"]-a["expose_m3"] for a in tanks]
        heads_in = list(cmd["pump_Pa"])
        # With a dry pickup, the bypass joins all voids to that tank.
        # Use a virtual piston for its combined headspace. Only full branches spill.
        hydraulic = [dict(a) for a in tanks]
        for tank in hydraulic:
            _static_head(tank)
        release = None
        finite = vents is not None and dry is not None
        trajectory = None
        if dry is not None:
            wet = 1-dry
            heads_in[dry] = 0.
        if dry is not None and not finite:
            a = hydraulic[dry]
            a.update(capacity_m3=a["capacity_m3"]+fsum(gaps),hydro_Pa_m=0.,wet=True)
            b = hydraulic[wet]
            drive = b["gas_Pa"]+b["hydro_Pa_m"]*(b["base_m"]+b["liquid_m3"]/b["area_m2"])+heads_in[wet]-a["gas_Pa"]
            if abs(drive)<1e-12*max(a["gas_Pa"],b["gas_Pa"]):
                def heating(tank):
                    return (tank.get("gas_wall_W_K",0.)*(tank.get("wall_K",0.)-tank["gas_K"])
                            /(tank["capacity_m3"]-tank["liquid_m3"]))
                drive = heating(b)-heating(a)
            active = any(g)
            if drive<0:
                g = [x if gap<c else 0. for x,gap,c in zip(g,gaps,capacities)]
            elif a["liquid_m3"]>=a["immerse_m3"]:
                # Stop spilling at the float until the remaining jackets fill.
                g = [x if gap else 0. for x,gap in zip(g,gaps)]
            if active and not any(g):
                release = (wet,1 if drive<0 else -1)
            pump.update(pump_Pa=heads_in)
        total = fsum(g)
        shares = [x/total if total else 0. for x in g]
        if dry is not None and not finite:
            limits[dry] = min([(c-gap)/f for c,gap,f in zip(capacities,gaps,shares)
                               if gap<c and f]+[cap*2])
            limits[wet] = min([limits[wet]]+[gap/f for gap,f in zip(gaps,shares) if gap and f])
            # Interlocked vent closes only after all jackets are full.
            spill = fsum(f for gap,f in zip(gaps,shares) if not gap)
            if spill and a["liquid_m3"]<a["immerse_m3"]:
                limits[wet] = min(limits[wet],(a["immerse_m3"]-a["liquid_m3"])/spill)
        equivalent = (1/total if total else 0.)+header_Pa_s_m3
        horizon = min(float(min(stops[j],loads[k+1])-t),max_step)
        path = []
        before = [dict(a) for a in hydraulic]
        if dual:
            heads_in = [h if a["wet"] else 0. for a,h in zip(tanks,heads_in)]
            dt,flows,trajectory,loss,heads,meters,audit,header,losses = _manifold_cushions.stroke(
                hydraulic,network,heads_in,g,header_Pa_s_m3,gamma,horizon,
                (columns,capacities) if mobile else None)
            if mobile:
                audit["admissions"] = splits
            sealed = audit["event"] != "seal"
            dv = [fsum(flow[i] for flow in flows) for i in range(2)]
            shares = [None]*len(lines)
        elif finite:
            dt,flows,trajectory,loss,heads,meters,audit,header,losses = _manifold_vents.stroke(
                hydraulic,vents,dry,heads_in,g,header_Pa_s_m3,gamma,horizon,gaps,capacities,cmd["vent_mode"])
            total_flow = fsum(flow[wet] for flow in flows)
            shares = [flow[wet]/total_flow if total_flow else 0. for flow in flows]
            dv = None
        else:
            dt,_,_,dv,_,loss,heads,meters,_,audit = _line_gas.stroke(
                hydraulic,pump,[cap,0.],cap,(0.,1.),gamma,[equivalent/2]*2,horizon,limits,path,
                isolated=not total,release=release)
        if dt<=0 or t+dt<=t:
            raise ValueError("unresolved manifold event time")
        for a,b in zip(tanks,hydraulic):
            for key in ("gas_Pa","gas_K","wall_K"):
                if key in b:
                    a[key] = b[key]
        if not finite and not dual:
            flows = [[d*f for d in dv] for f in shares]
        through = [True]*len(lines)
        events = []
        if dry is not None:
            old_gaps = list(gaps)
            for i,(flow,c,gap) in enumerate(zip(flows,capacities,gaps)):
                if gap or flow[wet]<0:
                    through[i] = False
                    flow[dry] = 0.
                    if not gap and dry==0:
                        columns[i] = [[],columns[i][0][::-1]]
                    new = gap-flow[wet]
                    if flow[wet]>0 and abs(new)<1e-11*c:
                        new = 0.
                        events.append(dict(branch=i,event="fill"))
                    if flow[wet]<0 and abs(new-c)<1e-11*c:
                        new = c
                        events.append(dict(branch=i,event="empty"))
                    if not 0<=new<=c:
                        raise ValueError("unresolved jacket liquid front")
                    gaps[i] = new
            audit.update(connected_ends=[dry],branch_events=events)
            if events:
                audit["event"] = "front"
            if not finite:
                # Split the common gas inventory into tank and branch contributions.
                q = tanks[dry]
                pv = q["gas_Pa"]*fsum(gaps)
                old_pv = previous[dry]["gas_Pa"]*fsum(old_gaps)
                for name,delta in (("stored_J",(pv-old_pv)/(gamma-1)),
                                   ("gas_nR_in_J_K",pv/q["gas_K"]-old_pv/previous[dry]["gas_K"])):
                    audit[name][dry] -= delta
                    audit[name][2] = delta
        ports = dv if dry is None else [fsum(flow[i] for flow in flows) for i in range(2)]
        out = [fsum(max(0.,flow[i]) for flow in flows) for i in range(2)] if dual else ports
        feeds = [tank_feed(a,d) for a,d in zip(tanks,out)]
        old = np.concatenate(walls)
        if not finite and not dual:
            # Integrate Q² independently along the dense trajectory for branch and header losses.
            integral = 0.
            if total:
                nodes,weights = np.polynomial.legendre.leggauss(6)
                for start,stop in zip(path[0].ts,path[0].ts[1:]):
                    half = .5*(stop-start)
                    y = path[0](start+half*(1+nodes))
                    drive = []
                    for i,a in enumerate(before):
                        volume = a["capacity_m3"]-a["liquid_m3"]
                        p = (a["gas_Pa"]*volume+(gamma-1)*(y[2+i]+y[5+i]))/(volume+y[i])
                        drive.append(p+a["hydro_Pa_m"]*(a["base_m"]+(a["liquid_m3"]-y[i])/a["area_m2"])
                                     +heads_in[i])
                    integral += float(half*(weights@((drive[0]-drive[1])/equivalent)**2))
            losses = [integral*f*f/x if x else 0. for f,x in zip(shares,g)]
            header = integral*header_Pa_s_m3
        dissipation = np.array([header,*losses])
        deposit = dissipation@routing if loss_to_liner is not None else np.zeros(len(capacity))
        branches = _transport(lines,columns,walls,cv,dt,dv,shares,feeds,path,solid,state,k,cuts,losses,
                              flows,full if dual else through,full if dual else [not gap for gap in gaps],
                              deposit,trajectory,dual,network["islands"] if mobile else None)
        if mobile:
            audit["volume_error_m3"] = _manifold_slugs.settle(
                network,columns,capacities,branches,audit["branch_events"])
        elif dual:
            for idx,(branch,c) in enumerate(zip(branches,capacities)):
                gas_m3 = fsum(a["volume_m3"] for a in network["nodes"] if a["branch"]==idx)
                branch.update(gas_m3=gas_m3,liquid_m3=c-gas_m3,
                    volume_error_m3=fsum(s["wet_m3"] for s in branch["segments"])-(c-gas_m3))
        if gas_bypass:
            for b,c,gap in zip(branches,capacities,gaps):
                b.update(gas_m3=gap,liquid_m3=c-gap,
                         volume_error_m3=fsum(s["wet_m3"] for s in b["segments"])-(c-gap))
        if vents is not None:
            for branch,vent in zip(branches,vents):
                branch["vent"] = dict(vent)
        jet = audit.get("jet_heat_J",[0.,0.])
        tank_heat = []
        mixing = 0.
        flux = [fsum(b["port_in_J"][i] for b in branches) for i in range(2)]
        for i,(a,d,q) in enumerate(zip(tanks,ports,flux)):
            vol = a["liquid_m3"]
            new = vol-d
            if dual:
                if i in audit.get("switched_pickups",[]):
                    a["wet"] = not a["wet"]
                    new = a["immerse_m3"] if a["wet"] else a["expose_m3"]
            elif a["wet"] and d>0 and audit["event"]=="trip" and abs(new-a["expose_m3"])<1e-11*cap:
                a["wet"] = False
                new = a["expose_m3"]
            elif not a["wet"] and new>=a["immerse_m3"]-1e-11*cap:
                new = a["immerse_m3"]
                if not any(gaps):
                    a["wet"] = True
                    audit["event"] = "trip"
                elif d<0:
                    audit["event"] = "float"
            if not 0<new<a["capacity_m3"]:
                raise ValueError("invalid shared reservoir level")
            old_vt = vol*a["temperature_K"]
            if dual:
                if not sealed and new <= a["expose_m3"]+1e-11*cap:
                    a["wet"] = False
                plume = audit["plume_exchange_m3"][i] if i in audit.get("lane_tanks",[]) else None
                mixing += _manifold_cushions.refill(a,out[i],new,feeds[i],(q-jet[i])/cv,dt,cv,
                    meters[i]["gravity_out_J"],_return_layer,stratify,plume)
            elif "lower_m3" in a:
                mixing += _return_layer(a,new,d,q/cv,dt,cv,stratify)
            else:
                a.update(liquid_m3=new,temperature_K=(old_vt-q/cv)/new)
            tank_heat.append(cv*(new*a["temperature_K"]-old_vt))
        exposed = any(not a["wet"] for a in tanks)
        liner = float(capacity@(np.concatenate(walls)-old))
        liquid = fsum(tank_heat)+fsum(b["stored_J"] for b in branches)
        work = fsum(h*d for h,d in zip(heads_in,ports))
        gravity = fsum(m["gravity_out_J"] for m in meters)
        gas = fsum(audit["stored_J"])+fsum(a["wall_capacity_J_K"]*(b["wall_K"]-a["wall_K"])
                   for a,b in zip(previous,tanks) if "wall_K" in a)
        t += dt
        row = dict(time_s=t,duration_s=dt,command=j,load=k,branches=branches,solid=dict(state),
                   head_Pa=heads,port_in_m3=ports,port_in_J=flux,reservoir_stored_J=tank_heat,
                   reservoirs=[dict(a) for a in tanks],gas_network=audit,pressure_budget=meters,
                   pump_work_J=work,gravity_out_J=gravity,gas_and_walls_J=gas,
                   resistance_J=loss,header_J=header,loss_error_J=loss-header-fsum(losses),
                   mechanical_error_J=work+gravity-gas-loss,liner_stored_J=liner,
                   liquid_and_tanks_J=liquid,thermal_error_J=state["input_J"]-state["stored_J"]-liner-liquid)
        if loss_to_liner is not None:
            # The system budget uses independently integrated rejected losses.
            rejected = fsum(q*(1-fsum(r)) for q,r in zip(dissipation,routing))
            row.update(loss_to_liner_J=deposit.tolist(),rejected_J=rejected,
                       thermal_error_J=row["thermal_error_J"]+fsum(deposit),
                       system_error_J=work+gravity+state["input_J"]-gas-rejected
                                      -state["stored_J"]-liner-liquid)
        if finite_mixing:
            row.update(mixing_potential_J=mixing,thermal_error_J=row["thermal_error_J"]-mixing)
            if "system_error_J" in row:
                row["system_error_J"] -= mixing
        if dual:
            potential = fsum(a["potential_change_J"] for a in tanks)
            correction = fsum(a["advection_heat_J"] for a in tanks)
            row[state_key] = deepcopy(network)
            row.update(potential_change_J=potential,
                       advection_heat_J=correction,withdrawn_m3=out,
                       returned_m3=[v-d for v,d in zip(out,ports)],
                       thermal_error_J=row["thermal_error_J"]+correction,
                       rejected_J=loss-fsum(deposit),
                       system_error_J=work+state["input_J"]-gas-loss+fsum(deposit)
                                      -state["stored_J"]-liner-liquid-potential)
        if "jet_heat_J" in audit:
            # Nozzle kinetic energy is thermalized in the returning stream.
            row["loss_error_J"] -= fsum(jet)+fsum(audit.get("suction_loss_J", []))
            row["rejected_J"] -= fsum(jet)
            row["thermal_error_J"] += fsum(jet)
            row["system_error_J"] += fsum(jet)
        if mobile and "motion" in network:
            stored = audit["branch_potential_J"]+audit["kinetic_change_J"]
            row["mechanical_error_J"] -= stored
            row["system_error_J"] -= stored
        rows.append(row)
        if journal:
            journal.append(dict(row,columns=columns,walls=walls))
    return dict(steps=rows,time_s=t,complete=bool(loads[-1]-t<=8*np.spacing(t)),
                pickup_exposed=exposed)
