"""Pressure feedback from insulated, gas-backed submerged tanks."""
from math import expm1, log1p, isfinite

from scipy.integrate import solve_ivp


def boundary(tanks, command, gamma):
    """Return absolute pressure and its exact signed volume integral."""
    boost = command.get("pump_Pa",[0.,0.])
    if len(boost)!=2 or not all(isfinite(x) for x in boost):
        raise ValueError("give two finite pump increments")
    terms = []
    for a,head,h in zip(tanks,command["head_Pa"],boost):
        if "gas_Pa" not in a:
            if h or head is None:
                raise ValueError("use absolute head for regulated tanks")
            terms.append(None)
            continue
        if not a["wet"] or head is not None:
            raise ValueError("keep gas-backed tanks submerged and use null head")
        air = a["capacity_m3"]-a["liquid_m3"]
        area = a["area_m2"]
        hydro = a["hydro_Pa_m"]
        z = a["base_m"]
        if not all(0<x<float("inf") for x in (air,area,hydro,a["gas_Pa"],a["gas_K"])) or not isfinite(z):
            raise ValueError("give positive tank gas state, area and hydrostatic gradient")
        terms.append((air,a["gas_Pa"],a["gas_K"],hydro/area,
                      hydro*(z+a["liquid_m3"]/area),h))

    def pressure(i,d):
        if terms[i] is None:
            return command["head_Pa"][i] if tanks[i]["wet"] else command["ambient_Pa"]
        air,p,t,k,b,h = terms[i]
        return p*(air/max(air+d,air*1e-10))**gamma+b-k*d+h

    def finish(dv):
        budgets = []
        for i,d in enumerate(dv):
            if terms[i] is None:
                budgets.append(dict(head_work_J=pressure(i,d)*d))
                continue
            air,p,t,k,b,h = terms[i]
            if air+d<=0:
                raise ValueError("tank overfill")
            factor = expm1((1-gamma)*log1p(d/air))
            gas_work = p*air*factor/(gamma-1)
            grav = d*(b-.5*k*d)
            budgets.append(dict(gas_work_in_J=gas_work,gravity_out_J=grav,
                                pump_work_J=h*d,head_work_J=h*d+grav-gas_work))
            tanks[i].update(gas_Pa=p*(air/(air+d))**gamma,gas_K=t*(1+factor))
        return budgets
    return pressure,finish


def stroke(v,cap,gas,gamma,vent,heads,resistance,wet,duration,limits,pressure,path):
    """Integrate port strokes until a change of topology or flow direction."""
    air = cap-sum(v)
    full = air==0
    if full:
        inlet = int(heads[1]>heads[0])
        if not wet[inlet] and heads[0]!=heads[1]:
            v = [0.,0.]
            v[1-inlet] = cap
            full = False
    mode = "full" if full else "vented" if vent else "sealed"
    p,t = vent or gas

    def rhs(_,y):
        a,b = pressure(0,y[0]),pressure(1,y[1])
        if full:
            left = (a-b)/sum(resistance)
            q = [left,-left]
        else:
            pocket = p if vent else p*(air/max(air-sum(y[:2]),1e-10*air))**gamma
            q = [(h-pocket)/r for h,r in zip((a,b),resistance)]
            if vent:
                for i in range(2):
                    if not wet[i]:
                        q[i] = min(q[i],0.)
                    if v[i]==0 and q[i]<0:
                        q[i] = 0.
        return [*q,sum(r*u*u for r,u in zip(resistance,q))]

    events = []
    labels = []
    def add(func,label,direction):
        func.terminal = True
        func.direction = direction
        events.append(func)
        labels.append(label)
    q0 = rhs(0,[0.,0.])
    for i in range(2):
        add(lambda _,y,i=i:y[i]-limits[i],"trip",1 if wet[i] else -1)
        if not full and v[i]>0:
            add(lambda _,y,i=i:v[i]+y[i],i,-1)
        if not full and not vent and abs(q0[i])*resistance[i]>1e-10*p:
            add(lambda s,y,i=i:rhs(s,y)[i],"reverse",-1 if q0[i]>0 else 1)
    if vent and not full:
        add(lambda _,y:air-sum(y[:2]),"fill",-1)
    sol = solve_ivp(rhs,(0,duration),[0.,0.,0.],method="Radau",dense_output=path is not None,events=events,
                    rtol=1e-10,atol=[cap*1e-13,cap*1e-13,max(heads)*cap*1e-13])
    if not sol.success:
        raise ValueError("unresolved tank pressure stroke")
    if path is not None:
        path.extend([sol.sol,sol.y[:2,0]])
    event = next((label for label,times in zip(labels,sol.t_events) if len(times)),None)
    dv = sol.y[:2,-1].tolist()
    end = [cap,0.] if full or event=="fill" else [a+b for a,b in zip(v,dv)]
    if event in (0,1):
        if not vent:
            raise ValueError("submerged seal lost")
        end[event] = 0.
    if min(end)<0 or sum(end)>cap or (mode=="sealed" and sum(end)>=cap):
        raise ValueError("unresolved column boundary")
    final = None
    if mode=="sealed":
        ratio = air/(cap-sum(end))
        final = p*ratio**gamma,t*ratio**(gamma-1)
    elif not full:
        final = vent
    return float(sol.t[-1]),mode,end,dv,final,float(sol.y[2,-1])
