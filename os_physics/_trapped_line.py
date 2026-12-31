"""Two liquid columns and an isolated ideal-gas pocket in a horizontal line."""
from math import expm1, log, sqrt, isfinite

from scipy.optimize import brentq

from .hydraulic import _pump_heads


def interval(lines, i, count):
    """Sample both drives on the hydraulic clock."""
    rows = []
    for line in lines:
        legs = []
        for leg in line["legs"]:
            if "pump" in leg:
                pump = dict(leg["pump"])
                pump["head_Pa"] = _pump_heads(pump,count)[i]
                leg = dict(leg,pump=pump)
            legs.append(leg)
        rows.append(dict(line,legs=legs))
    return rows


def prepare(lines, previous, owners, wet, positive, gamma):
    """Check data once per time step, before the chamber pressure iteration."""
    result = []
    for index,line in enumerate(lines):
        if (gamma is None or set(line)-{"gas_bath_K","gas_bath_W_K"} !=
                {"capacity_m3","elevation_m","gas_Pa","gas_K","legs"}
                or len(line["legs"]) != 2 or not isfinite(line["elevation_m"])
                or ("gas_bath_K" in line) != ("gas_bath_W_K" in line)):
            raise ValueError("give gamma, a horizontal trapped line and two liquid legs")
        if "gas_bath_K" in line:
            positive(line["gas_bath_K"],line["gas_bath_W_K"])
        state = previous["trapped_lines"][index] if previous else line
        cap = line["capacity_m3"]
        positive(cap,state["gas_Pa"],state["gas_K"])
        legs = []
        for leg,old in zip(line["legs"],state["legs"]):
            if (set(leg)-{"pump","gas_liquid_W_K","wall_node","wall_W_K"} !=
                    {"port","liquid_m3","reserve_m3","temperature_K","resistance_Pa_s_m3"}
                    or not wet.get(leg["port"])):
                raise ValueError("give submerged ports, liquid inventory and protected reserve")
            r,v,t,floor = (leg["resistance_Pa_s_m3"],old["liquid_m3"],
                           old["temperature_K"],leg["reserve_m3"])
            positive(r,v,t,floor)
            if floor > v:
                raise ValueError("trapped line below reserve")
            if "gas_liquid_W_K" in leg:
                positive(leg["gas_liquid_W_K"])
            if "wall_node" in leg or "wall_W_K" in leg:
                if type(leg.get("wall_node")) is not int or "wall_W_K" not in leg:
                    raise ValueError("give wall_node and wall_W_K together")
                positive(leg["wall_W_K"])
            pump = leg.get("pump",{})
            if "pump" in leg and set(pump)-{"reversible","drive_efficiency"} != {"head_Pa","curve_Pa_s2_m6"}:
                raise ValueError("give trapped pump head, drag and optional efficiency")
            eta = pump.get("drive_efficiency",1.)
            curve = pump.get("curve_Pa_s2_m6",0.)
            positive(eta)
            if eta > 1 or not 0 <= curve < float("inf"):
                raise ValueError("check pump efficiency and curve")
            legs.append((leg["port"],r,v,t,floor,leg.get("gas_liquid_W_K",0.),
                         pump.get("head_Pa",0.),curve,eta))
        if owners[legs[0][0]] == owners[legs[1][0]] or sum(x[2] for x in legs) >= cap:
            raise ValueError("give two different tanks and a positive trapped gas volume")
        result.append((line,legs,state))
    return result


def advance(prepared, head, supply_at, owners, dt, hydro, cv, gamma, walls):
    """Eliminate the pocket pressure locally for each pair of trial tank heads."""
    line,legs,state = prepared
    cap,z = line["capacity_m3"],line["elevation_m"]
    p0,t0 = state["gas_Pa"],state["gas_K"]
    volume = cap-sum(x[2] for x in legs)
    nr = state.get("gas_nR_J_K",p0*volume/t0)
    cgas = nr/(gamma-1)
    bath = line.get("gas_bath_K",t0)
    gb = dt*line.get("gas_bath_W_K",0.)
    feeds = [supply_at(x[0]) for x in legs]

    def evaluate(p, report=False):
        parts = []
        for (port,r,v,t,floor,k,h,b,eta),feed,(wall,gwall) in zip(legs,feeds,walls):
            drive = head[owners[port]]-hydro*z+h-p
            free = 2*drive/(r+sqrt(r*r+4*b*abs(drive)))
            # A float valve limits reverse displacement to retain a liquid seal.
            final = max(floor,v+dt*free)
            dv = final-v
            mass = cv*(v+max(0.,dv))
            mixed = t+cv*max(0.,dv)*(feed-t)/mass
            mass += dt*gwall
            mixed += dt*gwall*(wall-mixed)/mass
            conductance = dt*k*mass/(mass+dt*k)
            parts.append((final,dv,mass,mixed,conductance,drive,free))
        air = cap-sum(x[0] for x in parts)
        if air <= 0:
            if report:
                raise ValueError("unresolved pocket collapse, refine the clock")
            return -1.
        # Isentropic compression followed by simultaneous backward-Euler
        # gas/bath and gas/column exchange at fixed final gas volume.
        work = cgas*t0*expm1((gamma-1)*log(volume/air))
        temp = (cgas*t0+work+gb*bath+sum(x[4]*x[3] for x in parts))/(
            cgas+gb+sum(x[4] for x in parts))
        residual = (p*air-nr*temp)/(nr*temp)
        if not report:
            return residual
        if abs(residual)>1e-10:
            raise ValueError("unresolved trapped pressure, refine the clock")
        out = []
        for leg,part,feed,(wall,gwall) in zip(legs,parts,feeds,walls):
            port,r,v,t,floor,k,h,b,eta = leg
            final,dv,mass,mixed,g,drive,free = part
            heat = g*(temp-mixed)
            liquid = mixed+heat/mass
            wall_heat = dt*gwall*(wall-liquid)
            stored = cv*(v*(liquid-t)+dv*liquid)
            advected = cv*dv*(feed if dv>0 else liquid)
            q = dv/dt
            ideal = h*dv
            loss = ideal*(1/eta-1) if ideal>=0 else -ideal*(1-eta)
            drag = b*abs(q)**3*dt
            resistance = r*q*q*dt
            throttle = max(0.,(drive-r*q-b*q*abs(q))*dv) if final==floor else 0.
            endpoint = (p+hydro*z-head[owners[port]])*dv
            out.append(dict(port=port,liquid_m3=final,temperature_K=liquid,
                front_fraction=final/cap,flow_m3_s=q,free_flow_m3_s=free,
                stored_J=stored,advected_J=advected,gas_to_liquid_J=heat,
                wall_in_J=wall_heat,imbalance_J=stored-advected-heat-wall_heat,
                drive_input_J=ideal+loss,
                drive_loss_J=loss,pump_drag_J=drag,resistance_J=resistance,
                throttle_J=throttle,end_head_work_J=endpoint,
                mechanical_residual_J=ideal-endpoint-drag-resistance-throttle))
        external = gb*(bath-temp)
        stored = cgas*(temp-t0)
        return dict(legs=out,gas_m3=air,gas_Pa=p,gas_K=temp,gas_nR_J_K=nr,
                    gas_inventory_error_J_K=p*air/temp-nr,gas_stored_J=stored,
                    gas_work_in_J=work,gas_bath_in_J=external,
                    end_work_minus_integral_J=p*(volume-air)-work,
                    gas_imbalance_J=stored-work-external+sum(x["gas_to_liquid_J"] for x in out))

    upper = p0
    for _ in range(80):
        if evaluate(upper)>=0:
            break
        upper *= 2
    else:
        raise ValueError("trapped pressure bracket unresolved")
    return evaluate(brentq(evaluate,0.,upper,xtol=1e-12),True)
