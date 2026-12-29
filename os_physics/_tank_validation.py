"""Adiabatic stirred-tank response to piecewise linear liquid feed rates."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, least_squares


def _history(edges, streams, h_in, table, initial_K, params):
    # Integrating factor on each linear segment. Quadrature sees no rate kinks.
    mass = np.exp(params[-1])
    n = len(streams)
    times = [t+d for (t,_),d in zip(streams,params[n:])]
    grid = np.unique(np.concatenate([edges]+[t[(t>edges[0])&(t<edges[-1])] for t in times]))
    rates = np.column_stack([g*np.interp(grid,t,y) for t,(_,y),g in zip(times,streams,params)])
    load = rates@h_in/mass
    drain = rates.sum(axis=1)/mass
    h = float(table.enthalpy(initial_K))
    out = []
    for i,dt in enumerate(np.diff(grid)):
        a,b = drain[i:i+2]
        x,y = load[i:i+2]
        # Integrate backward from the end. Restrict quadrature to the
        # final 50 residence times so very small inventories stay resolved.
        decay = dt*(a+b)/2
        width = 1.
        if decay>50:
            width = (100/dt)/(b+np.sqrt(b*b+100*(a-b)/dt))
        def integrand(u):
            return (u*x+(1-u)*y)*np.exp(-dt*u*(b+u*(a-b)/2))
        h = h*np.exp(-decay)+dt*quad(integrand,0,width,epsrel=1e-11,epsabs=0)[0]
        if grid[i+1]==edges[len(out)+1]:
            bound = table.enthalpy(table.t[-1])
            if not np.isfinite(h) or not -1e-10*bound<=h<=(1+1e-10)*bound:
                raise ValueError("tank enthalpy integration outside fluid range")
            h = np.clip(h,0,bound)
            out.append(brentq(lambda T: table.enthalpy(T)-h,table.t[0],table.t[-1]))
    return np.array(out)


def validate(edges,feeds,streams,outlet,table,shifts,clocks,fit,reserve,test,recorded,*,
             source,inventory_bounds_kg,initial_K,sigma_K,rank_rtol=1e-8,wall=None,initial_study=None):
    from .calorimetry import _channel

    bounds = np.asarray(inventory_bounds_kg,float)
    if (not isinstance(source,str) or not source.strip() or bounds.shape!=(2,)
            or not np.isfinite(bounds).all() or not 0<bounds[0]<bounds[1]
            or not table.t[0]<=initial_K<=table.t[-1] or not 0<sigma_K<np.inf
            or not 0<rank_rtol<1):
        raise ValueError("check tank source, inventory bounds, initial K, sigma_K and rank_rtol")
    if list(test)!=list(range(len(edges)-1-len(test),len(edges)-1)):
        raise ValueError("tank test_intervals must be the final consecutive intervals")
    if shifts and any(np.any(v) for v in (shifts["common_K"],shifts["outlet_K"],
                                          shifts["inlet_K"],*shifts["feeds_K"].values())):
        raise ValueError("tank requires calibrated probes without scenario shifts")
    inlet = []
    for feed in feeds.values():
        _,z = _channel("inlet",feed["inlet"],True)
        if np.ptp(z)>0:
            raise ValueError("tank requires constant inlet temperatures")
        inlet.append(z[0])
    t,z = _channel("outlet",outlet,True,clocks.get("outlet"))
    if outlet.get("response_s",0) or not np.isin(edges[1:],t).all():
        raise ValueError("tank needs direct outlet observations at interval ends")
    observations = np.interp(edges[1:],t,z)
    train = np.ones(len(observations),bool)
    train[[*reserve,*test]] = False
    h_in = table.enthalpy(inlet)
    if initial_study is not None and not (wall and wall.get("joint_uncertainty")):
        raise ValueError("initial_study requires wall.joint_uncertainty")
    rows = []
    for index in fit["validated"]["indices"]:
        item = fit["attempts"][index]
        fixed = np.r_[item["gains"],item["offsets_s"]]
        if wall is not None:
            from ._tank_wall import fit_wall, ledger
            def run(initial):
                row = fit_wall(edges,streams,h_in,table,initial,fixed,bounds,
                               sigma_K,observations,train,test,rank_rtol,**wall)
                if row["status"]=="fitted":
                    row["ledger"] = ledger(edges,streams,h_in,table,initial,fixed,recorded,t,z,
                                           row,item,fit,test)
                return row
            rows.append(dict(index=index,**run(initial_K)))
            if initial_study is not None:
                from ._tank_uncertainty import initial_cases
                rows[-1]["initial_study"] = initial_cases(run,table,initial_K,fit,**initial_study)
            continue
        def error(x):
            return (_history(edges,streams,h_in,table,initial_K,np.r_[fixed,x])-observations)/sigma_K
        lo,hi = np.log(bounds)
        sol = least_squares(lambda x:error(x)[train],[(lo+hi)/2],bounds=([lo],[hi]),jac="3-point")
        row = dict(index=index)
        rows.append(row)
        if not sol.success or sol.active_mask.any() or np.linalg.norm(sol.jac)<=rank_rtol:
            row["status"] = "unresolved_inventory"
            continue
        params = np.r_[fixed,sol.x]
        # Compare thermal-only and joint rank in gain, seconds and log mass.
        slopes = []
        for i in range(len(params)):
            step = np.zeros_like(params)
            step[i] = 1e-5*max(abs(params[i]),1)
            if i<len(streams):
                step[i] = min(step[i],params[i]/2)
            elif i<len(fixed):
                t = streams[i-len(streams)][0]+params[i]
                step[i] = min(step[i],(edges[0]-t[0])/2,(t[-1]-edges[-1])/2)
                if step[i]<=0:
                    raise ValueError("pad rate logs for timing sensitivity")
            plus,minus = [_history(edges,streams,h_in,table,initial_K,params+s*step) for s in (1,-1)]
            slopes.append((plus-minus)/(2*step[i]*sigma_K))
        thermal = np.column_stack(slopes)[train]
        def rank(j):
            s = np.linalg.svd(j,compute_uv=False)
            return dict(rank=int(np.sum(s>s[0]*rank_rtol)),singular_values=s.tolist())
        flow = np.asarray(item["whitened_mass_jacobian"])
        flow = np.column_stack([flow,np.zeros(len(flow))])
        residual = error(sol.x)*sigma_K
        row.update(status="fitted",inventory_kg=float(np.exp(sol.x[0])),
                   errors_K=residual.tolist(),thermal_only=rank(thermal),
                   joint=rank(np.vstack([thermal,flow])),
                   training_rmse_K=float(np.sqrt(np.mean(residual[train]**2))),
                   test_rmse_K=float(np.sqrt(np.mean(residual[test]**2))))
    return dict(source=source,attempts=rows,test_intervals=test)
