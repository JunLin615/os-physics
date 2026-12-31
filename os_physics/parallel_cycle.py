"""Parallel closed circuits with finite liners thermally coupled through solid bodies."""
import argparse
import json
from inspect import signature
from math import exp, expm1, fsum, isfinite, isclose

import numpy as np
from scipy.sparse import block_diag, csr_matrix

from . import line_cycle, solid_loop, _line_wet


def compile_case(lines, *, times_s, bodies, frame, jackets, shell_segments, audit_m,
                 interfaces=(), heaters=()):
    """Use one closed shell per circuit. Number liner nodes consecutively across lines."""
    if not lines or len(lines)!=len(shell_segments):
        raise ValueError("give one fully segmented jacket body per line")
    branches = []
    walls = []
    cv = lines[0]["heat_capacity_J_m3K"]
    groups = [set(s["node"] for s in group) for group in shell_segments.values()]
    for line in lines:
        if ("segments" in line or "solid" in line or line["heat_capacity_J_m3K"]!=cv
                or line.get("continuous_wet",True) is not True):
            raise ValueError("omit segments and solid, use continuous wetting and common liquid cv")
        start = len(walls)
        walls.extend(line["wall_K"])
        nodes = list(range(start,len(walls)))
        if not nodes or set(nodes) not in groups:
            raise ValueError("use consecutive nodes of one shell per circuit")
        branches.append(dict(nodes=nodes))
    if any(a.get("body") not in shell_segments for a in jackets):
        raise ValueError("give embedded jacket triangles only")
    network = dict(times_s=times_s,capacity_J_K=[None]*len(walls),initial_K=walls)
    cooling = dict(branches=branches,heat_capacity_J_m3K=cv)
    model = solid_loop._solve(bodies,network,cooling,jackets,frame=frame,
        interfaces=interfaces,heaters=heaters,audit_m=audit_m,subtract_jackets="shell",
        shell_segments=shell_segments,line={})
    circuits = [dict(a,continuous_wet=True,segments=[model["segments"][j] for j in b["nodes"]])
                for a,b in zip(lines,branches)]
    graph = model["solid"]
    offset = len(graph["initial_K"])
    for circuit,branch in zip(circuits,branches):
        nodes = branch["nodes"]
        links = circuit.pop("axial_W_K",[0.]*(len(nodes)-1))
        if len(links)!=len(nodes)-1 or any(not 0<=g<np.inf for g in links):
            raise ValueError("give one nonnegative axial conductance per adjacent pair")
        graph["links"].extend([[offset+i,offset+i+1,g] for i,g in zip(nodes,links) if g])
    return dict(lines=circuits,solid=graph,times_s=times_s)


def resistance(base,columns,tanks,options):
    parcels = columns[0]+columns[1]
    size = fsum(v for v,_ in parcels)
    mean = (fsum(v*t for v,t in parcels)/size if size else
            .5*sum(a["temperature_K"] for a in tanks))
    factor = exp(options["slope"]*(mean-options["reference"]))
    r = [x*factor for x in base]
    line_cycle._positive(*r)
    return r,mean


def tank_feed(tank,d):
    if "lower_m3" not in tank or d<=0:
        return tank["temperature_K"]
    # Integrated withdrawal from a stirred pickup layer replenished from above.
    x = d/tank["lower_m3"]
    top = tank["upper_K"]
    return top+(tank["lower_K"]-top)*(-expm1(-x)/x if x else 1.)


def stratify(tank,new,d,flux,dt,cv):
    lower = tank["lower_m3"]
    upper = new-lower
    if upper<=0:
        raise ValueError("upper return layer depleted")
    low,high = tank["lower_K"],tank["upper_K"]
    if d>0:
        low = high+(low-high)*exp(-d/lower)
    else:
        high = ((tank["liquid_m3"]-lower)*high-flux)/upper
    mean = (low*lower+high*upper)/new
    delta = (high-low)*exp(-dt*tank.get("mix_W_K",0.)*(1/lower+1/upper)/cv)
    if tank.get("convective_adjustment",False):
        # Positive thermal expansion: a hotter bottom layer is buoyantly unstable.
        tank["overturn_J"] = max(0.,-delta)*cv*lower*upper/new
        delta = max(0.,delta)
    tank.update(liquid_m3=new,temperature_K=mean,lower_K=mean-delta*upper/new,
                upper_K=mean+delta*lower/new)


def _check_layers(tanks):
    for a in tanks:
        if any(k in a for k in ("lower_m3","lower_K","upper_K","mix_W_K","convective_adjustment")):
            if type(a.get("convective_adjustment",False))!=bool:
                raise ValueError("convective_adjustment must be boolean")
            vol = a["liquid_m3"]
            lo = a["lower_m3"]
            line_cycle._positive(lo,a["lower_K"],a["upper_K"])
            mean = (a["lower_K"]*lo+a["upper_K"]*(vol-lo))/vol
            if (not lo<min(a["expose_m3"],vol) or not 0<=a.get("mix_W_K",0.)<np.inf
                    or not isclose(mean,a["temperature_K"],rel_tol=1e-12)):
                raise ValueError("check lower volume, layer mixing and mean tank temperature")


def _branch(line,end,checkpoint):
    case = dict(line)
    slope = case.pop("log_resistance_per_K",0.)
    ref = case.pop("reference_K",300.)
    args = signature(line_cycle.solve).bind(**case)
    args.apply_defaults()
    if (not isfinite(slope) or not case.get("gas_network") or not case.get("continuous_wet")
            or "solid" in case or not case.get("reservoirs")):
        raise ValueError("use continuous wet lines with closed gas networks and finite log slope")
    durations = [c["duration_s"] for c in case["commands"]]
    line_cycle._positive(ref,*durations)
    stops = np.cumsum(durations).tolist()
    if not stops or not isclose(stops[-1],end,rel_tol=1e-15):
        raise ValueError("all circuits must finish at the final solid time")
    stops[-1] = end
    _check_layers(case["reservoirs"])
    options = dict(stops=stops,slope=slope,reference=ref)
    return options,line_cycle._strokes(**args.arguments,parallel=options,checkpoint=checkpoint)


def solve(*,lines,solid,times_s,max_step_s=None,manifold=None,journal=None,budget=None):
    return _run(lines=lines,solid=solid,times_s=times_s,max_step_s=max_step_s,manifold=manifold,
                journal=journal,budget=budget)


def stream(directory, case, *, source, revision, resume=False, budget=None):
    """Append up to budget synchronous strokes, restarting all circuits together."""
    from .field_store import Journal
    if type(resume)!=bool or budget is not None and (type(budget)!=int or budget<0):
        raise ValueError("give boolean resume and nonnegative stroke budget")
    fields = dict(temperature_K=dict(path="solid/temperature_K",unit="K",dtype="float64"))
    journal = Journal(directory,fields,frame=case["solid"]["frame"],source=source,
                      revision=revision,case=dict(analysis="parallel_cycle",inputs=case),resume=resume)
    return _run(**case,journal=journal,budget=budget)


def _run(*,lines,solid,times_s,max_step_s=None,journal=None,budget=None,manifold=None):
    if (not lines or len(times_s)<2 or len(solid["power_W"])!=len(times_s)-1
            or times_s[0]!=0 or not np.all(np.isfinite(times_s)) or min(np.diff(times_s))<=0):
        raise ValueError("give increasing solid times from zero and one power vector per interval")
    end = times_s[-1]
    if max_step_s is None:
        max_step_s = end
    line_cycle._positive(max_step_s)
    loads = np.asarray(times_s)

    capacity = np.concatenate([a["wall_capacity_J_K"] for a in lines])
    cuts = np.cumsum([len(a["wall_K"]) for a in lines])[:-1]
    nodes = [s["node"] for a in lines for s in a["segments"]]
    if nodes!=list(range(len(capacity))):
        raise ValueError("preserve compiled circuit and liner order")
    if manifold is not None:
        from ._manifold_cycle import run
        return run(lines,solid,loads,max_step_s,capacity,cuts,journal,budget,**manifold)
    t = 0.
    state = dict(temperature_K=solid["initial_K"])
    saved = [None]*len(lines)
    if journal and journal.count:
        last = journal.read(journal.count-1)
        t,state,saved = last["time_s"],last["solid"],last["restart"]
    options,tasks = zip(*[_branch(a,end,b) for a,b in zip(lines,saved)])
    stops = np.unique([*times_s,*[s for o in options for s in o["stops"]]])
    wall = np.concatenate([b["wall_K"] if b else a["wall_K"] for a,b in zip(lines,saved)])
    previous = [b["tanks"] if b else a["reservoirs"] for a,b in zip(lines,saved)]
    rows = []
    while end-t>8*np.spacing(t) and (budget is None or len(rows)<budget):
        k = int(loads.searchsorted(t+8*np.spacing(t),side="right"))-1
        target = stops[stops.searchsorted(t+8*np.spacing(t),side="right")]
        for o in options:
            o["horizon_s"] = min(max_step_s,float(target-t))
        dt = min(next(task) for task in tasks)
        if dt<=0 or t+dt<=t:
            raise ValueError("unresolved parallel event interval")
        blocks,rhs = zip(*(task.send(dt) for task in tasks))
        solution = _line_wet._couple(solid,state,k,dt,block_diag([csr_matrix(m) for m in blocks]),np.concatenate(rhs))
        branches,saved = zip(*(task.send(x) for task,x in zip(tasks,np.split(solution,cuts))))
        t += dt
        liner = float(capacity@(solution-wall))
        wall = solution
        liquid = fsum(b["stored_J"]+fsum(b["reservoir_stored_J"]) for b in branches)
        pump = fsum(h*d for a,b in zip(lines,branches) for h,d,wet in zip(
            a["commands"][b["command"]].get("pump_Pa",[0.,0.]),b["port_in_m3"],b["wet"]) if wet)
        gravity = fsum(p["gravity_out_J"] for b in branches for p in b["pressure_budget"])
        loss = fsum(b["resistance_J"] for b in branches)
        # Use actual wall energy changes, independent of the gas integrator's heat meters.
        gas = fsum(fsum(b["gas_network"]["stored_J"]) for b in branches)
        gas += fsum(u["wall_capacity_J_K"]*(v["wall_K"]-u["wall_K"])
                    for old,b in zip(previous,branches) for u,v in zip(old,b["reservoirs"])
                    if "wall_K" in u)
        previous = [b["reservoirs"] for b in branches]
        row = dict(time_s=t,duration_s=dt,load=k,solid=dict(state),branches=list(branches),
                   liner_stored_J=liner,liquid_and_tanks_J=liquid,
                   thermal_error_J=state["input_J"]-state["stored_J"]-liner-liquid,
                   pump_work_J=pump,gravity_out_J=gravity,resistance_J=loss,
                   gas_and_walls_J=gas,mechanical_error_J=pump+gravity-loss-gas)
        rows.append(row)
        if journal:
            journal.append(dict(row,restart=list(saved)))
    return dict(steps=rows,time_s=t,complete=bool(end-t<=8*np.spacing(t)))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",type=argparse.FileType("r"))
    print(json.dumps(solve(**json.load(parser.parse_args().case)),allow_nan=False))
