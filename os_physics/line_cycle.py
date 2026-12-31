"""Horizontal line between two prescribed pressure boundaries, in SI units."""
import argparse
import json
from math import isfinite, fsum

import numpy as np
from scipy.integrate import solve_ivp


def _positive(*values):
    if not all(0 < v < float("inf") for v in values):
        raise ValueError("expected positive finite inputs")


def _stroke(v, cap, gas, gamma, vent, heads, resistance, wet, duration):
    """Volume coordinates point inward from each end."""
    air = cap-sum(v)
    if air == 0:
        # An uncovered end admits air only on suction. Otherwise it spills.
        q = (heads[0]-heads[1])/sum(resistance)
        inlet = int(q<0)
        if wet[inlet] or q == 0:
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
        dt,event = min(stops+[(duration,3)])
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
    sol = solve_ivp(rhs,(0,duration),[*v,0.],events=empty,method="Radau",
                    rtol=2e-10,atol=[cap*1e-12,cap*1e-12,p*cap*1e-12])
    if sol.status==1:
        raise ValueError("submerged seal lost, open purge or refine boundary schedule")
    end = sol.y[:2,-1].tolist()
    if not sol.success or min(end)<0 or sum(end)>=cap:
        raise ValueError("unresolved gas stroke")
    ratio = air/(cap-sum(end))
    return duration,"sealed",end,[b-a for a,b in zip(v,end)],(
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
    for j,(seg,parts) in enumerate(zip(segments,cells)):
        # Eliminate each parcel from the backward Euler wall equation.
        vol = seg["volume_m3"]
        fill = fsum(v for _,v,_ in parts)
        b = dt*h[j]*seg["wall_m2"]/vol
        fraction = b/(cv+b)
        old = walls[j]
        walls[j] += fraction*cv*fsum(v*(t-old) for _,v,t in parts)/(
            wall_capacity[j]+fraction*cv*fill)
        for i,v,t in parts:
            updated[i].append((v,t+fraction*(walls[j]-t)))
        mean = fsum(v*t for _,v,t in parts)/fill if fill else None
        area.append(dict(node=seg["node"],wet_m3=fill,capacity_J_K=fill*cv,
                         liquid_K=mean+fraction*(walls[j]-mean) if fill else None,
                         wet_m2=fill/vol*seg["wall_m2"],wall_K=walls[j],
                         wall_to_liquid_J=wall_capacity[j]*(old-walls[j])))
    updated[1].reverse()
    return updated,area


def solve(*,segments,wall_K,wall_capacity_J_K,h_W_m2K,heat_capacity_J_m3K,
          liquid_m3,liquid_K,resistance_Pa_s_m3,gas_Pa,gas_K,gamma,commands):
    """Apply ordered, constant head and port states. See docs/return_tanks.md."""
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
    rows = []
    time = 0.
    def energy():
        return cv*fsum(x*t for col in columns for x,t in col)
    for k,cmd in enumerate(commands):
        remaining = cmd["duration_s"]
        wet,heads,feeds = cmd["wet"],cmd["head_Pa"],cmd["feed_K"]
        _positive(remaining,*heads,*feeds,cmd["ambient_Pa"],cmd["ambient_K"])
        if (any(len(a)!=2 for a in (wet,heads,feeds))
                or any(type(a)!=bool for a in [*wet,cmd["purge"]])
                or any(not w and p!=cmd["ambient_Pa"] for w,p in zip(wet,heads))):
            raise ValueError("give two port states with exposed ends at ambient pressure")
        vent = (cmd["ambient_Pa"],cmd["ambient_K"]) if cmd["purge"] or not all(wet) else None
        for _ in range(8):
            air = cap-sum(v)
            old = energy()
            dt,mode,end,dv,next_gas,loss = _stroke(v,cap,gas,gamma,vent,heads,r,wet,remaining)
            if dt<=0:
                raise ValueError("unresolved line transition")
            if mode=="full":
                i = int(dv[0]<0)
                if i:
                    columns[0].reverse()
                columns[0].insert(0,(abs(dv[0]),feeds[i]))
                columns[0].reverse()
                outgoing = _advect(columns[0],-abs(dv[0]),0.)
                if not i:
                    columns[0].reverse()
                net = cv*(abs(dv[0])*feeds[i]+outgoing)
            else:
                if air==0 and not wet[0]:
                    columns = [[],columns[0][::-1]]
                net = cv*fsum(_advect(col,d,t) for col,d,t in zip(columns,dv,feeds))
                if sum(end)==cap:
                    columns = [columns[0]+columns[1][::-1],[]]
            columns,stations = _exchange(columns,segments,walls,wall_capacity_J_K,
                                         h_W_m2K,cv,dt)
            new_air = cap-sum(end)
            p,t = next_gas or (0.,1.)
            stored = (p*new_air-gas[0]*air)/(gamma-1)
            work = stored if mode=="sealed" else p*(air-new_air)
            head_work = fsum(a*b for a,b in zip(heads,dv))
            time += dt
            rows.append(dict(command=k,time_s=time,duration_s=dt,mode=mode,
                head_work_J=head_work,resistance_J=loss,
                mechanical_residual_J=head_work-work-loss,
                port_in_m3=dv,liquid_m3=sum(end),gas_m3=new_air,
                gas_Pa=p if new_air else None,gas_K=t if new_air else None,
                gas_nR_in_J_K=p*new_air/t-gas[0]*air/gas[1],
                gas_work_in_J=work,gas_stored_J=stored,vent_energy_in_J=stored-work,
                segments=stations,advected_J=net,stored_J=energy()-old,
                imbalance_J=energy()-old-net-fsum(s["wall_to_liquid_J"] for s in stations),
                volume_error_m3=fsum(s["wet_m3"] for s in stations)-sum(end)))
            v,gas = end,(p,t)
            remaining -= dt
            if remaining<=0:
                break
        else:
            raise ValueError("too many line events")
    return dict(capacity_m3=cap,steps=rows,columns_m3_K=columns)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=argparse.FileType("r"))
    print(json.dumps(solve(**json.load(parser.parse_args().job)),allow_nan=False))
