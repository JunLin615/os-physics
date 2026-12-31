"""Horizontal line between two prescribed pressure boundaries, in SI units."""
import argparse
import json
from math import isfinite, fsum

import numpy as np
from scipy.integrate import solve_ivp


def _positive(*values):
    if not all(0 < v < float("inf") for v in values):
        raise ValueError("expected positive finite inputs")


def _stroke(v, cap, gas, gamma, vent, heads, resistance, wet, duration, limits, path):
    """Volume coordinates point inward from each end."""
    def cut(flow):
        return min([duration]+[limit/q for limit,q in zip(limits,flow) if limit*q>0])
    air = cap-sum(v)
    if air == 0:
        # An uncovered end admits air only on suction. Otherwise it spills.
        q = (heads[0]-heads[1])/sum(resistance)
        inlet = int(q<0)
        if wet[inlet] or q == 0:
            duration = cut([q,-q])
            return duration, "full", v, [duration*q,-duration*q], None, duration*q*q*sum(resistance)
        v = [0.,0.]
        v[1-inlet] = cap
    if vent:
        p,t = vent
        q = [(h-p)/r for h,r in zip(heads,resistance)]
        for i in range(2):
            if not wet[i]:
                q[i] = min(q[i],0.)
            if v[i]==0:
                q[i] = max(q[i],0.)
        stops = [(-v[i]/u,i) for i,u in enumerate(q) if u<0]
        if sum(q)>0:
            stops.append((air/sum(q),2))
        dt,event = min(stops+[(cut(q),3)])
        end = [a+dt*u for a,u in zip(v,q)]
        if event==2:
            end = [cap,0.]
        elif event<2:
            end[event] = 0.
        return dt,"vented",end,[dt*u for u in q],(p,t),dt*sum(a*u*u for a,u in zip(resistance,q))

    p,t = gas
    def rhs(_, y):
        a = max(cap-sum(y[:2]),1e-12*air)
        pressure = p*(air/a)**gamma
        q = [(h-pressure)/r for h,r in zip(heads,resistance)]
        return [*q,sum(r*u*u for r,u in zip(resistance,q))]

    # Submerged float seats prevent gas escape into either reservoir.
    # Stop if a seat is reached and expose the limit to the caller.
    def empty(_, y):
        return min(y[:2])
    empty.terminal = True
    empty.direction = -1
    events = [empty]
    for i,limit in enumerate(limits):
        if isfinite(limit):
            def uncover(_,y,i=i,limit=limit):
                return y[i]-v[i]-limit
            uncover.direction = 1
            uncover.terminal = True
            events.append(uncover)
    # A column can reverse as the pocket approaches equilibrium. Transport
    # the outgoing plug before ingesting the next inlet, even for zero net.
    for i,flow in enumerate(rhs(0,v)[:2]):
        if abs(flow)*resistance[i]>1e-12*p:
            def reverse(t,y,i=i):
                return rhs(t,y)[i]
            reverse.direction = -1 if flow>0 else 1
            reverse.terminal = True
            events.append(reverse)
    sol = solve_ivp(rhs,(0,duration),[*v,0.],events=events,method="Radau",dense_output=path is not None,
                    rtol=2e-10,atol=[cap*1e-12,cap*1e-12,p*cap*1e-12])
    if path is not None:
        path.extend([sol.sol,sol.y[:2,0]])
    if len(sol.t_events[0]):
        raise ValueError("submerged seal lost, open purge or refine boundary schedule")
    end = sol.y[:2,-1].tolist()
    if not sol.success or min(end)<0 or sum(end)>=cap:
        raise ValueError("unresolved gas stroke")
    ratio = air/(cap-sum(end))
    return float(sol.t[-1]),"sealed",end,[b-a for a,b in zip(v,end)],(
        p*ratio**gamma,t*ratio**(gamma-1)),float(sol.y[2,-1])


def _advect(parcels,dv,feed):
    """Nearest port first. Return signed incoming volume times temperature."""
    if dv>=0:
        if dv:
            parcels.insert(0,(dv,feed))
        return dv*feed
    energy = 0.
    while dv<0 and parcels:
        v,t = parcels.pop(0)
        take = min(-dv,v)
        energy -= take*t
        dv += take
        if v>take:
            parcels.insert(0,(v-take,t))
    return energy


def _exchange(columns,segments,walls,wall_capacity,h,cv,dt):
    # Intersect each translated liquid parcel with station volume intervals.
    area = []
    cells = [[] for _ in segments]
    for i,col in enumerate(columns):
        j = 0 if not i else len(segments)-1
        left = segments[j]["volume_m3"]
        for v,t in col:
            while v>0 and 0<=j<len(segments):
                take = min(v,left)
                cells[j].append((i,take,t))
                v -= take
                left -= take
                if left==0:
                    j += -1 if i else 1
                    if 0<=j<len(segments):
                        left = segments[j]["volume_m3"]
    updated = [[],[]]
    right = []
    for j,(seg,parts) in enumerate(zip(segments,cells)):
        # Eliminate each parcel from the backward Euler wall equation.
        vol = seg["volume_m3"]
        fill = fsum(v for _,v,_ in parts)
        b = dt*h[j]*seg["wall_m2"]/vol
        fraction = b/(cv+b)
        old = walls[j]
        walls[j] += fraction*cv*fsum(v*(t-old) for _,v,t in parts)/(
            wall_capacity[j]+fraction*cv*fill)
        right.append([])
        for i,v,t in parts:
            # Both columns were binned port first. Reverse only station
            # order on the right, never the plugs within one station.
            target = right[-1] if i else updated[0]
            target.append((v,t+fraction*(walls[j]-t)))
        mean = fsum(v*t for _,v,t in parts)/fill if fill else None
        area.append(dict(node=seg["node"],wet_m3=fill,capacity_J_K=fill*cv,
                         liquid_K=mean+fraction*(walls[j]-mean) if fill else None,
                         wet_m2=fill/vol*seg["wall_m2"],wall_K=walls[j],
                         wall_to_liquid_J=wall_capacity[j]*(old-walls[j])))
    updated[1] = [plug for group in reversed(right) for plug in group]
    return updated,area


def solve(*,segments,wall_K,wall_capacity_J_K,h_W_m2K,heat_capacity_J_m3K,
          liquid_m3,liquid_K,resistance_Pa_s_m3,gas_Pa,gas_K,gamma,commands,reservoirs=None,
          gas_network=False, continuous_wet=False, solid=None):
    """Apply ordered, constant head and port states. See docs/return_tanks.md."""
    return _run(**locals())


def stream(directory, case, *, source, revision, frame, resume=False, budget=None):
    """Commit a complete liquid and gas state after each resolved stroke."""
    from inspect import signature
    from .field_store import Journal
    args = signature(solve).bind(**case)
    args.apply_defaults()
    if type(resume)!=bool or budget is not None and (type(budget)!=int or budget<0):
        raise ValueError("give boolean resume and nonnegative stroke budget")
    if case.get("solid") and frame!=case["solid"]["frame"]:
        raise ValueError("use the compiled solid frame")
    fields = {"wall_K":dict(path="wall_K",unit="K",dtype="float64")}
    journal = Journal(directory,fields,frame=frame,source=source,revision=revision,
                      case=dict(analysis="line_cycle",inputs=case),resume=resume)
    return _run(**args.arguments,journal=journal,budget=budget)


def _run(**kwargs):
    # Single-line mode has no synchronization points.
    task = _strokes(**kwargs)
    try:
        next(task)
    except StopIteration as result:
        return result.value
    raise RuntimeError("unexpected parallel synchronization")


def _strokes(*,segments,wall_K,wall_capacity_J_K,h_W_m2K,heat_capacity_J_m3K,
         liquid_m3,liquid_K,resistance_Pa_s_m3,gas_Pa,gas_K,gamma,commands,reservoirs,
         gas_network,continuous_wet,solid,journal=None,budget=None,parallel=False,checkpoint=None):
    if type(continuous_wet)!=bool:
        raise ValueError("continuous_wet must be boolean")
    solid_state = None
    if solid is not None:
        if not continuous_wet or len(commands)!=len(solid["power_W"]):
            raise ValueError("use continuous wet transfer and one solid load per command")
        solid_state = dict(temperature_K=solid["initial_K"])
    cv = heat_capacity_J_m3K
    walls = list(wall_K)
    r = resistance_Pa_s_m3
    if (not segments or not commands or
            any(len(a)!=len(segments) for a in (walls,wall_capacity_J_K,h_W_m2K))
            or any(len(a)!=2 for a in (liquid_m3,liquid_K,r))
            or min(liquid_m3)<0 or not all(isfinite(a) for a in liquid_m3)
            or not all(0<=a<float("inf") for a in h_W_m2K)):
        raise ValueError("give two ends and one wall per ordered segment")
    _positive(cv,*walls,*wall_capacity_J_K,*liquid_K,*r,gas_Pa,gas_K,gamma-1)
    for s in segments:
        _positive(s["volume_m3"],s["wall_m2"])
        if not np.isclose(s["capacity_J_K"],cv*s["volume_m3"],rtol=1e-10,atol=0):
            raise ValueError("inconsistent segment capacity")
    if (len({s["branch"] for s in segments})!=1 or
            [s["position"] for s in segments]!=list(range(len(segments)))):
        raise ValueError("order segments along one branch starting at zero")
    cap = fsum(s["volume_m3"] for s in segments)
    v = list(liquid_m3)
    if sum(v)>cap+1e-13*cap:
        raise ValueError("line overfilled")
    columns = [[(x,t)] if x else [] for x,t in zip(v,liquid_K)]
    if abs(cap-sum(v))<=1e-13*cap:
        v = [cap,0.]
        columns = [columns[0]+columns[1],[]]
    gas = (gas_Pa,gas_K)
    if reservoirs is not None:
        if len(reservoirs)!=2:
            raise ValueError("give two finite reservoirs")
        tanks = [dict(a) for a in reservoirs]
        for a in tanks:
            _positive(a["temperature_K"],a["liquid_m3"],a["capacity_m3"])
            low,high = a["expose_m3"],a["immerse_m3"]
            vol = a["liquid_m3"]
            if (type(a["wet"])!=bool or not 0<low<high<a["capacity_m3"]
                    or vol>a["capacity_m3"] or (vol<=low and a["wet"])
                    or (vol>=high and not a["wet"])):
                raise ValueError("check reservoir volume, wet state and trip levels")
    feedback = reservoirs is not None and any("gas_Pa" in a for a in tanks)
    if type(gas_network)!=bool or (gas_network and not feedback):
        raise ValueError('gas_network requires closed reservoirs')
    rows = []
    time = 0.
    def energy():
        return cv*fsum(x*t for col in columns for x,t in col)
    first = count = 0
    remainder = 0.
    if journal and journal.count:
        checkpoint = journal.read(journal.count-1)
    if checkpoint:
        state = checkpoint
        first,count,remainder = state["next"],state["count"],state["remaining_s"]
        time,walls,v,gas = state["time_s"],state["wall_K"],state["v"],state["gas"]
        solid_state = state.get("solid")
        columns,tanks = state["columns"],state["tanks"]

    def report(done):
        result = dict(capacity_m3=cap,steps=rows,columns_m3_K=columns)
        if journal:
            result.update(complete=done,committed=journal.count,time_s=time)
        return result

    for k in range(first,len(commands)):
        cmd = commands[k]
        remaining = remainder or cmd["duration_s"]
        heads = cmd["head_Pa"]
        if reservoirs is None:
            wet,feeds = cmd["wet"],cmd["feed_K"]
        else:
            if "feed_K" in cmd or "wet" in cmd:
                raise ValueError("finite reservoirs determine supply temperature and wet flag")
            wet = [a["wet"] for a in tanks]
            feeds = [a["temperature_K"] for a in tanks]
        if gas_network:
            from . import _line_gas
            _line_gas.validate(tanks,cmd)
            heads = [a['gas_Pa'] for a in tanks]
        elif feedback:
            from . import _line_pressure
            if len(heads)!=2:
                raise ValueError("give two heads")
            pressure,finish = _line_pressure.boundary(tanks,cmd,gamma)
            heads = [pressure(i,0.) for i in range(2)]
        elif "pump_Pa" in cmd:
            raise ValueError("use pump_Pa only for gas-backed tanks")
        _positive(remaining,*heads,*feeds,cmd["ambient_Pa"],cmd["ambient_K"])
        if (any(len(a)!=2 for a in (wet,heads,feeds))
                or any(type(a)!=bool for a in [*wet,cmd["purge"]])
                or (reservoirs is None and any(not w and p!=cmd["ambient_Pa"] for w,p in zip(wet,heads)))):
            raise ValueError("give two port states with exposed ends at ambient pressure")
        from itertools import count as counter
        for index in (counter(count) if parallel else range(count,256)):
            if journal and budget is not None and len(rows)>=budget:
                return report(False)
            limits = [float("inf")]*2
            if reservoirs is not None:
                wet = [a["wet"] for a in tanks]
                feeds = [a["temperature_K"] for a in tanks]
                heads = [h if w else cmd["ambient_Pa"] for h,w in zip(cmd["head_Pa"],wet)]
                limits = [a["liquid_m3"]-a["expose_m3" if a["wet"] else "immerse_m3"]
                          for a in tanks]
            vent = (cmd["ambient_Pa"],cmd["ambient_K"]) if cmd["purge"] or not all(wet) else None
            air = cap-sum(v)
            old = energy()
            path = [] if continuous_wet else None
            if parallel:
                from .parallel_cycle import resistance, tank_feed
                r,mean = resistance(resistance_Pa_s_m3,columns,tanks,parallel)
                # Trial integration updates the headspaces and gas walls.
                trial = [dict(a) for a in tanks]
                proposed = _line_gas.stroke(trial,cmd,v,cap,gas,gamma,r,
                                             parallel["horizon_s"],limits,path)
                horizon = yield proposed[0]
                if horizon < proposed[0]:
                    path = []
                    proposed = _line_gas.stroke(tanks,cmd,v,cap,gas,gamma,r,horizon,limits,path)
                    if proposed[0]!=horizon:
                        raise ValueError("inconsistent parallel event time, reduce max_step_s")
                else:
                    tanks = trial
                (dt,mode,end,dv,next_gas,loss,heads,budgets,gas_work,audit) = proposed
                feeds = [tank_feed(a,d) for a,d in zip(tanks,dv)]
            elif gas_network:
                (dt,mode,end,dv,next_gas,loss,heads,budgets,gas_work,audit) = _line_gas.stroke(
                    tanks,cmd,v,cap,gas,gamma,r,remaining,limits,path)
            elif feedback:
                pressure,finish = _line_pressure.boundary(tanks,cmd,gamma)
                heads = [pressure(i,0.) for i in range(2)]
                _positive(*heads)
                dt,mode,end,dv,next_gas,loss = _line_pressure.stroke(
                    v,cap,gas,gamma,vent,heads,r,wet,remaining,limits,pressure,path)
                budgets = finish(dv)
            else:
                dt,mode,end,dv,next_gas,loss = _stroke(
                    v,cap,gas,gamma,vent,heads,r,wet,remaining,limits,path)
            if dt<=0:
                raise ValueError("unresolved line transition")
            if continuous_wet:
                from ._line_wet import prepare, _couple
                from scipy.optimize import brentq
                def clock(i, fraction):
                    if not path or fraction==0 or fraction==1:
                        return dt*fraction
                    def residual(t):
                        return (path[0](t)[i]-path[1][i])/dv[i]-fraction
                    return brentq(residual,0,dt)
                if mode!="full" and air==0 and not wet[0]:
                    columns = [[],columns[0][::-1]]
                lhs,rhs,finish_wet = prepare(
                    columns,segments,walls,wall_capacity_J_K,h_W_m2K,cv,dt,dv,feeds,
                    mode=="full",sum(end)==cap,clock)
                if parallel:
                    solution = yield lhs,rhs
                elif solid is None:
                    solution = np.linalg.solve(lhs,rhs)
                else:
                    solution = _couple(solid,solid_state,k,dt,lhs,rhs)
                columns,flux,heat,exposure = finish_wet(solution)
                columns,stations = _exchange(columns,segments,walls,wall_capacity_J_K,
                                             h_W_m2K,cv,0.)
                for station,s,q,e in zip(stations,segments,heat,exposure):
                    station.update(wall_to_liquid_J=q,wet_m2_s=e*s["wall_m2"]/s["volume_m3"])
            else:
                if mode=="full":
                    i = int(dv[0]<0)
                    if i:
                        columns[0].reverse()
                    columns[0].insert(0,(abs(dv[0]),feeds[i]))
                    columns[0].reverse()
                    outgoing = _advect(columns[0],-abs(dv[0]),0.)
                    if not i:
                        columns[0].reverse()
                    flux = [outgoing,outgoing]
                    flux[i] = abs(dv[0])*feeds[i]
                else:
                    if air==0 and not wet[0]:
                        columns = [[],columns[0][::-1]]
                    flux = [_advect(col,d,t) for col,d,t in zip(columns,dv,feeds)]
                    if sum(end)==cap:
                        columns = [columns[0]+columns[1][::-1],[]]
                columns,stations = _exchange(columns,segments,walls,wall_capacity_J_K,
                                             h_W_m2K,cv,dt)
            net = cv*fsum(flux)
            new_air = cap-sum(end)
            p,t = next_gas or (0.,1.)
            stored = (p*new_air-gas[0]*air)/(gamma-1)
            work = stored if mode=="sealed" else p*(air-new_air)
            if gas_network:
                work = gas_work
            head_work = fsum(a*b for a,b in zip(heads,dv))
            if feedback:
                head_work = fsum(b["head_work_J"] for b in budgets)
            time += dt
            rows.append(dict(command=k,time_s=time,duration_s=dt,mode=mode,
                head_work_J=head_work,resistance_J=loss,
                mechanical_residual_J=head_work-work-loss,
                wet=wet,head_Pa=heads,port_in_J=[cv*x for x in flux],
                port_in_m3=dv,liquid_m3=sum(end),gas_m3=new_air,
                gas_Pa=p if new_air else None,gas_K=t if new_air else None,
                gas_nR_in_J_K=p*new_air/t-gas[0]*air/gas[1],
                gas_work_in_J=work,gas_stored_J=stored,vent_energy_in_J=stored-work,
                segments=stations,advected_J=net,stored_J=energy()-old,
                imbalance_J=energy()-old-net-fsum(s["wall_to_liquid_J"] for s in stations),
                volume_error_m3=fsum(s["wet_m3"] for s in stations)-sum(end)))
            if solid is not None:
                rows[-1]["solid"] = dict(solid_state)
            if gas_network:
                rows[-1].update(gas_network=audit,vent_energy_in_J=0.,
                                bypass_energy_in_J=stored-work)
            if reservoirs is not None:
                if feedback:
                    rows[-1]["pressure_budget"] = budgets
                changes = []
                for a,d,e,limit in zip(tanks,dv,flux,limits):
                    vol = a["liquid_m3"]
                    new = vol-d
                    if abs(d-limit)<=1e-11*min(cap,abs(limit)*1e6):
                        new = a["expose_m3" if a["wet"] else "immerse_m3"]
                        a["wet"] = not a["wet"]
                    if not 0<new<=a["capacity_m3"]:
                        raise ValueError("reservoir empty or overflowing")
                    old_t = a["temperature_K"]
                    if parallel and "lower_m3" in a:
                        from .parallel_cycle import stratify
                        stratify(a,new,d,e,dt,cv)
                    else:
                        a.update(temperature_K=(vol*old_t-e)/new,liquid_m3=new)
                    changes.append(cv*(new*a["temperature_K"]-vol*old_t))
                rows[-1].update(reservoirs=[dict(a) for a in tanks],
                                reservoir_stored_J=changes,
                                exchange_error_J=net+fsum(changes))
            v,gas = end,(p,t)
            remaining -= dt
            if parallel:
                rows[-1].update(resistance_Pa_s_m3=r,resistance_temperature_K=mean)
                remaining = parallel["stops"][k]-time
                if abs(remaining)<=8*np.spacing(time):
                    remaining = 0.
                at_end = remaining<=0
                yield rows.pop(),dict(time_s=time,wall_K=walls,columns=columns,v=v,gas=gas,
                                      tanks=tanks,next=k+int(at_end),remaining_s=max(remaining,0.),
                                      count=0)
            if journal:
                journal.append(dict(time_s=time,solid=solid_state,wall_K=walls,columns=columns,v=v,gas=gas,
                                    tanks=tanks if reservoirs is not None else None,
                                    next=k+int(remaining<=0),remaining_s=max(remaining,0.),
                                    count=index+1 if remaining>0 else 0,step=rows[-1]))
            if remaining<=0:
                count = 0
                remainder = 0.
                break
        else:
            raise ValueError("too many line events")
    return report(True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=argparse.FileType("r"))
    print(json.dumps(solve(**json.load(parser.parse_args().job)),allow_nan=False))
