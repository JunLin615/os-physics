"""Common pressure headers feeding full jackets. One gas and hydraulic solve per stroke."""
from math import fsum, isclose, isfinite

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import block_diag, csr_matrix

from . import _line_gas, _line_wet, line_cycle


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


def _transport(lines,columns,walls,cv,dt,dv,shares,feeds,path,solid,state,k,cuts,losses):
    def clock(i,f):
        if f==0 or f==1:
            return f*dt
        return brentq(lambda t:path[0](t)[i]/dv[i]-f,0.,dt)

    def energy(col):
        return cv*fsum(v*t for v,t in col[0])

    blocks,rhs,finish = zip(*[
        _line_wet.prepare(col,a["segments"],w,a["wall_capacity_J_K"],a["h_W_m2K"],
                          cv,dt,[d*f for d in dv],feeds,True,True,clock)
        for a,col,w,f in zip(lines,columns,walls,shares)])
    x = _line_wet._couple(solid,state,k,dt,block_diag([csr_matrix(m) for m in blocks]),
                           np.concatenate(rhs))
    rows = []
    for j,(a,w,accept,solution,f) in enumerate(zip(lines,walls,finish,np.split(x,cuts),shares)):
        old = energy(columns[j])
        col,flux,heat,exposure = accept(solution)
        columns[j],stations = line_cycle._exchange(col,a["segments"],w,a["wall_capacity_J_K"],
                                                    a["h_W_m2K"],cv,0.)
        for s,m,q,e in zip(stations,a["segments"],heat,exposure):
            s.update(wall_to_liquid_J=q,wet_m2_s=e*m["wall_m2"]/m["volume_m3"])
        change = energy(columns[j])-old
        rows.append(dict(segments=stations,share=f,port_in_m3=[f*d for d in dv],
                         port_in_J=[cv*y for y in flux],stored_J=change,resistance_J=losses[j],
                         imbalance_J=change-fsum(heat)-cv*fsum(flux)))
    return rows


def run(lines,solid,loads,max_step,capacity,cuts,journal,budget,*,reservoirs,gamma,commands,
        header_Pa_s_m3=0.):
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
    _check_layers(tanks)
    durations = [c["duration_s"] for c in commands]
    line_cycle._positive(gamma-1,*durations)
    stops = np.cumsum(durations,dtype=float)
    if not isclose(stops[-1],loads[-1],rel_tol=1e-15):
        raise ValueError("pump commands and solid loads must end together")
    stops[-1] = loads[-1]
    state = dict(temperature_K=solid["initial_K"])
    t = 0.
    exposed = False
    if journal and journal.count:
        last = journal.read(journal.count-1)
        t,state,tanks = last["time_s"],last["solid"],last["reservoirs"]
        columns,walls = last["columns"],last["walls"]
        exposed = last["gas_network"]["event"]=="trip"

    rows = []
    while not exposed and loads[-1]-t>8*np.spacing(t) and (budget is None or len(rows)<budget):
        k = int(loads.searchsorted(t+8*np.spacing(t),side="right"))-1
        j = int(stops.searchsorted(t+8*np.spacing(t),side="right"))
        cmd = commands[j]
        if set(cmd)-{"duration_s","pump_Pa","conductance_fraction"}:
            raise ValueError("use duration_s, pump_Pa and optional conductance_fraction")
        valves = cmd.get("conductance_fraction",[1.]*len(lines))
        if len(valves)!=len(lines) or any(not 0<=f<=1 for f in valves):
            raise ValueError("give one conductance fraction in [0,1] per circuit")
        pump = dict(head_Pa=[None,None],purge=False,pump_Pa=cmd["pump_Pa"])
        _line_gas.validate(tanks,pump)
        g = []
        for a,col,f in zip(lines,columns,valves):
            r,_ = resistance([a["resistance_Pa_s_m3"]],col,tanks,dict(
                slope=a.get("log_resistance_per_K",0.),reference=a.get("reference_K",300.)))
            g.append(f/r[0])
        total = fsum(g)
        shares = [x/total if total else 0. for x in g]
        # When isolated, zero flow is imposed even as the gas walls keep exchanging heat.
        pair = 1/total if total else 0.
        equivalent = pair+header_Pa_s_m3
        horizon = min(float(min(stops[j],loads[k+1])-t),max_step)
        previous = [dict(a) for a in tanks]
        path = []
        limits = [a["liquid_m3"]-a["expose_m3"] for a in tanks]
        dt,_,_,dv,_,loss,heads,meters,_,audit = _line_gas.stroke(
            tanks,pump,[cap,0.],cap,(0.,1.),gamma,[equivalent/2]*2,horizon,limits,path,
            isolated=not total)
        if dt<=0 or t+dt<=t:
            raise ValueError("unresolved manifold event time")
        exposed = audit["event"]=="trip"
        feeds = [tank_feed(a,d) for a,d in zip(tanks,dv)]
        old = np.concatenate(walls)
        # Integrate Q² independently along the dense trajectory for branch and header losses.
        integral = 0.
        if total:
            nodes,weights = np.polynomial.legendre.leggauss(6)
            for start,stop in zip(path[0].ts,path[0].ts[1:]):
                half = .5*(stop-start)
                y = path[0](start+half*(1+nodes))
                drive = []
                for i,a in enumerate(previous):
                    volume = a["capacity_m3"]-a["liquid_m3"]
                    p = (a["gas_Pa"]*volume+(gamma-1)*(y[2+i]+y[5+i]))/(volume+y[i])
                    drive.append(p+a["hydro_Pa_m"]*(a["base_m"]+(a["liquid_m3"]-y[i])/a["area_m2"])
                                 +cmd["pump_Pa"][i])
                integral += float(half*(weights@((drive[0]-drive[1])/equivalent)**2))
        losses = [integral*f*f/x if x else 0. for f,x in zip(shares,g)]
        branches = _transport(lines,columns,walls,cv,dt,dv,shares,feeds,path,solid,state,k,cuts,losses)
        tank_heat = []
        flux = [fsum(b["port_in_J"][i] for b in branches) for i in range(2)]
        for i,(a,d,q) in enumerate(zip(tanks,dv,flux)):
            vol = a["liquid_m3"]
            new = vol-d
            if exposed and d>0:
                a["wet"] = False
            if not 0<new<a["capacity_m3"]:
                raise ValueError("invalid shared reservoir level")
            old_vt = vol*a["temperature_K"]
            if "lower_m3" in a:
                stratify(a,new,d,q/cv,dt,cv)
            else:
                a.update(liquid_m3=new,temperature_K=(old_vt-q/cv)/new)
            tank_heat.append(cv*(new*a["temperature_K"]-old_vt))
        liner = float(capacity@(np.concatenate(walls)-old))
        liquid = fsum(tank_heat)+fsum(b["stored_J"] for b in branches)
        work = fsum(h*d for h,d in zip(cmd["pump_Pa"],dv))
        gravity = fsum(m["gravity_out_J"] for m in meters)
        gas = fsum(audit["stored_J"])+fsum(a["wall_capacity_J_K"]*(b["wall_K"]-a["wall_K"])
                   for a,b in zip(previous,tanks) if "wall_K" in a)
        header = integral*header_Pa_s_m3
        t += dt
        row = dict(time_s=t,duration_s=dt,command=j,load=k,branches=branches,solid=dict(state),
                   head_Pa=heads,port_in_m3=dv,port_in_J=flux,reservoir_stored_J=tank_heat,
                   reservoirs=[dict(a) for a in tanks],gas_network=audit,pressure_budget=meters,
                   pump_work_J=work,gravity_out_J=gravity,gas_and_walls_J=gas,
                   resistance_J=loss,header_J=header,loss_error_J=loss-header-fsum(losses),
                   mechanical_error_J=work+gravity-gas-loss,liner_stored_J=liner,
                   liquid_and_tanks_J=liquid,thermal_error_J=state["input_J"]-state["stored_J"]-liner-liquid)
        rows.append(row)
        if journal:
            journal.append(dict(row,columns=columns,walls=walls))
    return dict(steps=rows,time_s=t,complete=bool(loads[-1]-t<=8*np.spacing(t)),
                pickup_exposed=exposed)
