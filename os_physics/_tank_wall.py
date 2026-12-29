"""Infer mixed inventory, wall storage, exchange and outlet probe lag."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares


def _history(edges, streams, h_in, table, initial_K, fixed, params, audit=None, bath=None, *, drift=None, heater=None, wall_heater=None, log_power_jac=None, wall_share_jac=None):
    ambient = bath["temperature_K"] if bath else 0.
    leak = bath["conductance_W_K"] if bath else 0.
    # Optional fifth log parameter is the bath conductance.
    fit_leak = len(params)>=5
    if fit_leak:
        if not bath:
            raise ValueError("leak tangent requires a bath")
        leak = np.exp(params[4])
    m,c,g,tau = np.exp(params[:4])
    width = len(params)
    end = 3+3*width
    if np.isscalar(initial_K):
        initial_K = (initial_K,)*3
    liquid0,wall0,probe0 = initial_K
    n = len(streams)
    times = [t+d for (t,_),d in zip(streams,fixed[n:])]
    grid = np.unique(np.concatenate([edges]+[t[(t>edges[0])&(t<edges[-1])] for t in times]))
    if audit is not None:
        samples = audit["samples"]
        grid = np.union1d(grid,samples)
        probe_trace = [probe0]
    rates = np.column_stack([gain*np.interp(grid,t,y) for t,(_,y),gain in zip(times,streams,fixed)])
    # In the scale study all streams share the observation knots. Correct
    # the knots before interpolating. The sixth parameter is a log gain
    # amplitude, the seventh the log absolute heat scale.
    if drift is not None:
        if not np.array_equal(edges,grid) or (audit and audit.get("joint")):
            raise ValueError("drift requires aligned knots without joint meter tangents")
        rates *= np.exp(params[5]*drift[:,None])
    power = heater*np.exp(-params[6]) if heater is not None else np.zeros(len(grid)-1)
    wall_power = wall_heater*np.exp(-params[6]) if wall_heater is not None else np.zeros_like(power)
    if log_power_jac is not None:
        # Log efficiency changes both sources in proportion. A change
        # in wall share only redistributes the same deposited power.
        forcing = np.stack([power/m,wall_power/c,np.zeros_like(power)],axis=1)
        heater_jac = forcing[:,:,None]*log_power_jac[:,None,:]
        if wall_share_jac is not None:
            moved = (power+wall_power)[:,None]*wall_share_jac
            heater_jac[:,0] -= moved/m
            heater_jac[:,1] += moved/c
    source,flow = rates@h_in,rates.sum(axis=1)
    h_grid = table.enthalpy(table.t)
    cp = np.asarray(table.summary["cp_J_kgK"])
    slope = np.diff(cp)/np.diff(table.t)

    def invert(h):
        j = min(len(slope)-1,max(0,int(h_grid.searchsorted(h))-1))
        dh = h-h_grid[j]
        heat = np.sqrt(max(0,cp[j]**2+2*slope[j]*dh))
        return table.t[j]+2*dh/(cp[j]+heat),heat

    state = np.r_[table.enthalpy(liquid0),wall0,probe0,np.zeros(3*width)]
    joint = audit is not None and audit.get("joint",False)
    if audit is not None:
        state = np.r_[state,0.,0.,0.]
    if joint:
        state = np.r_[state,np.zeros(6*n)]
        # Rate slopes are constant inside each segment. Take them on
        # the right side of the left knot, including coincident readings.
        def slope_on_grid(t,y,gain):
            idx = np.clip(np.searchsorted(t,grid[:-1],side="right")-1,0,len(t)-2)
            return gain*(np.diff(y)/np.diff(t))[idx]
        slopes = np.column_stack([slope_on_grid(t,y,gain) for t,(_,y),gain in zip(times,streams,fixed)])
    meter_start = end+3
    meter_end = meter_start+(6*n if joint else 0)
    if bath and audit is not None:
        # Cumulative bath loss and its thermal / meter derivatives.
        state = np.r_[state,np.zeros(width+1+(2*n if joint else 0))]
    rows = []
    for i,dt in enumerate(np.diff(grid)):
        def rhs(t,z):
            h,w,p = z[:3]
            u = t/dt
            incoming = (1-u)*source[i]+u*source[i+1]
            rate = (1-u)*flow[i]+u*flow[i+1]
            fluid,heat = invert(h)
            exchange = g*(fluid-w)
            loss = leak*(w-ambient)
            dh,dw,dp = (incoming-rate*h-exchange+power[i])/m,(exchange-loss+wall_power[i])/c,(fluid-p)/tau
            # State sensitivities to log(m), log(C), log(G), log(tau).
            a = np.array([[(-rate-g/heat)/m,g/m,0],
                          [g/(c*heat),-(g+leak)/c,0],[1/(tau*heat),0,-1/tau]])
            b = np.array([[-dh,0,-exchange/m,0],[0,-dw,exchange/c,0],[0,0,0,-dp]])
            if fit_leak:
                b = np.column_stack((b,[0.,-loss/c,0.]))
            if drift is not None:
                correction = ((1-u)*drift[i]*(source[i]-flow[i]*h)
                              +u*drift[i+1]*(source[i+1]-flow[i+1]*h))
                b = np.column_stack((b,[correction/m,0.,0.]))
            if heater is not None:
                b = np.column_stack((b,[-power[i]/m,-wall_power[i]/c,0.]))
            if log_power_jac is not None:
                b = np.column_stack((b,heater_jac[i]))
            derivative = np.concatenate(([dh,dw,dp],(a@z[3:end].reshape(3,width)+b).ravel()))
            if audit is not None:
                probe_h = table.enthalpy(np.clip(p,table.t[0],table.t[-1]))
                derivative = np.concatenate((derivative,[rate*h-incoming,rate*probe_h-incoming,exchange]))
                if joint:
                    forcing = a@z[meter_start:meter_end].reshape(3,2*n)
                    delta = (h_in-h)/m
                    forcing[0,:n] += delta*((1-u)*rates[i]+u*rates[i+1])/fixed[:n]
                    forcing[0,n:] -= delta*slopes[i]
                    derivative = np.concatenate((derivative,forcing.ravel()))
                if bath:
                    loss_jac = leak*z[3+width:3+2*width]
                    if fit_leak:
                        loss_jac[4] += loss
                    meter_jac = leak*z[meter_start+2*n:meter_start+4*n] if joint else []
                    derivative = np.concatenate((derivative,[loss],loss_jac,meter_jac))
            return derivative

        step = solve_ivp(rhs,(0,dt),state,method="DOP853",rtol=1e-9,atol=1e-10)
        if not step.success:
            raise ValueError("tank wall integration failed, check time scales")
        state = step.y[:,-1]
        if audit is not None:
            probe_trace.append(state[2])
        if grid[i+1]==edges[len(rows)+1]:
            rows.append(state)
    rows = np.asarray(rows)
    if (not np.isfinite(rows).all() or np.any(rows[:,0]<h_grid[0]-1e-8)
            or np.any(rows[:,0]>h_grid[-1]+1e-8)):
        raise ValueError("wall fit leaves the fluid temperature domain")
    fluid = np.array([invert(h)[0] for h in rows[:,0]])
    sensitivities = rows[:,3:end].reshape(-1,3,width)
    if audit is not None:
        # Replay the forward probe at the log cadence, with the fitted meters.
        probe = np.interp(grid,samples,np.interp(samples,grid,probe_trace))
        probe = np.clip(probe,table.t[0],table.t[-1])
        reference = np.full_like(grid,table.t[0])
        energy = table.energy(grid,reference,probe,flow,(0.,0.))
        sampled = np.add.reduceat(energy-.5*(source[1:]+source[:-1])*np.diff(grid),
                                  np.searchsorted(grid,edges)[:-1])
        exported,continuous,transfer = np.diff(np.vstack([np.zeros(3),rows[:,end:meter_start]]),axis=0).T
        liquid = m*np.diff(np.r_[table.enthalpy(liquid0),rows[:,0]])
        wall = c*np.diff(np.r_[wall0,rows[:,1]])
        cumulative = m*sensitivities[:,0]+c*sensitivities[:,1]
        cumulative[:,0] += m*(rows[:,0]-table.enthalpy(liquid0))
        cumulative[:,1] += c*(rows[:,1]-wall0)
        loss = 0.
        if bath:
            loss = np.diff(np.r_[0.,rows[:,meter_end]])
            loss_jac = rows[:,meter_end+1:meter_end+1+width]
            cumulative += loss_jac
            if fit_leak:
                audit["bath_gradient"] = np.diff(np.vstack([np.zeros(width),loss_jac]),axis=0)
            audit["bath_loss_J"] = loss
        supplied = (power+wall_power)*np.diff(edges) if heater is not None else 0.
        if heater is not None:
            cumulative[:,6] += np.cumsum(supplied)
        if log_power_jac is not None:
            cumulative[:,7:] -= np.cumsum(supplied[:,None]*log_power_jac,axis=0)
        audit.update(exported_J=exported,continuous_probe_J=continuous,sampled_probe_J=sampled,
                     wall_transfer_J=transfer,liquid_storage_J=liquid,wall_storage_J=wall,
                     imbalance_J=exported+liquid+wall+loss-supplied,
                     gradient=-np.diff(np.vstack([np.zeros(width),cumulative]),axis=0))
        if joint:
            direct = rows[:,meter_start:meter_end].reshape(-1,3,2*n)
            cumulative = m*direct[:,0]+c*direct[:,1]
            if bath:
                cumulative += rows[:,meter_end+1+width:]
            audit.update(direct_temperatures=direct[:,1:],
                         direct_heat=-np.diff(np.vstack([np.zeros(2*n),cumulative]),axis=0))
    fluid_jac = sensitivities[:,0]/table.enthalpy.derivative()(np.clip(fluid,table.t[0],table.t[-1]))[:,None]
    return fluid,rows[:,1:3],sensitivities[:,1:],fluid_jac


def fit_wall(edges,streams,h_in,table,initial_K,fixed,bounds,sigma_K,observations,train,test,rtol,*,
             capacity_bounds_J_K,conductance_bounds_W_K,response_bounds_s,
             wall_K=None,wall_sigma_K=None,probe_intervals=None,wall_intervals=None,
             joint_uncertainty=False,bath=None):
    if bath is not None:
        if (not isinstance(bath,dict) or set(bath)!={"source","temperature_K","conductance_W_K"}
                or not isinstance(bath["source"],str) or not bath["source"].strip()
                or type(bath["temperature_K"]) not in (int,float)
                or not table.t[0]<=bath["temperature_K"]<=table.t[-1]
                or type(bath["conductance_W_K"]) not in (int,float)
                or not 0<=bath["conductance_W_K"]<np.inf):
            raise ValueError("provide bath source, temperature_K in table and nonnegative conductance_W_K")
    if type(joint_uncertainty) is not bool:
        raise ValueError("joint_uncertainty must be boolean")
    limits = np.asarray([bounds,capacity_bounds_J_K,conductance_bounds_W_K,response_bounds_s],float)
    if (limits.shape!=(4,2) or not np.isfinite(limits).all() or np.any(limits<=0)
            or np.any(limits[:,0]>=limits[:,1])):
        raise ValueError("require positive increasing tank wall parameter bounds")
    def mask(selection):
        selected = train.copy()
        if selection is not None:
            selected[:] = False
            for i in selection:
                if type(i) is not int or not 0<=i<len(train) or selected[i] or not train[i]:
                    raise ValueError("select unique training intervals for each sensor")
                selected[i] = True
        if not selected.any():
            raise ValueError("provide training observations")
        return selected

    probe = mask(probe_intervals)
    measured = np.column_stack([np.zeros(len(train)),observations])
    valid = np.column_stack([np.zeros(len(train),bool),probe])
    noise = np.array([1.,sigma_K])
    if wall_K is not None or wall_sigma_K is not None or wall_intervals is not None:
        wall = np.asarray(wall_K,float)
        if (wall.shape!=train.shape or not np.isfinite(wall).all() or min(wall)<=0
                or type(wall_sigma_K) not in (int,float) or not 0<wall_sigma_K<np.inf):
            raise ValueError("provide positive wall_K per interval end and wall_sigma_K")
        measured[:,0] = wall
        noise[0] = wall_sigma_K
        valid[:,0] = mask(wall_intervals)
    if valid.sum()<4:
        return dict(status="insufficient_observations",observations=int(valid.sum()))

    cache = {}
    def model(x):
        if not np.array_equal(cache.get("x"),x):
            fluid,y,jac,fluid_jac = _history(edges,streams,h_in,table,initial_K,fixed,x,bath=bath)
            cache.update(x=x.copy(),fluid=fluid,y=y,jac=jac/noise[None,:,None],fluid_jac=fluid_jac)
        return cache

    def residual(x):
        return ((model(x)["y"]-measured)/noise)[valid]

    def jacobian(x):
        return model(x)["jac"][valid]

    lo,hi = np.log(limits.T)
    sol = least_squares(residual,(lo+hi)/2,jac=jacobian,bounds=(lo,hi),max_nfev=50)
    data = model(sol.x)
    def spectrum(j):
        s = np.linalg.svd(j,compute_uv=False)
        return dict(rank=int(np.sum(s>max(1.,s[0])*rtol)),singular_values=s.tolist())

    result = dict(observations=int(valid.sum()),probe_only=spectrum(data["jac"][probe,1]),combined=spectrum(sol.jac),
                  chi_square=float(sol.fun@sol.fun))
    if bath:
        result["bath"] = dict(bath)
    reasons = []
    if not sol.success:
        reasons.append("optimizer_failure")
    if sol.active_mask.any():
        reasons.append("active_bounds")
    if result["combined"]["rank"]<4:
        reasons.append("rank_deficient")
    if reasons:
        # Preserve the candidate for diagnosis, never as an accepted fit.
        names = ("inventory_kg","capacity_J_K","conductance_W_K","response_s")
        active = {name:("lower" if side<0 else "upper")
                  for name,side in zip(names,sol.active_mask) if side}
        diagnostic = dict(reasons=reasons,active_bounds=active,
                          candidate=dict(zip(names,np.exp(sol.x).tolist())),
                          half_chi_square_gradient_log=dict(zip(names,sol.grad.tolist())),
                          evaluations=int(sol.nfev),termination=sol.message)
        return dict(result,status="unresolved_wall_fit",diagnostic=diagnostic)
    u,s,v = np.linalg.svd(sol.jac,full_matrices=False)
    factor = v.T/s
    if joint_uncertainty:
        result["_influence"] = (factor@u.T,valid,noise)
    m,c,g,tau = np.exp(sol.x)
    result.update(status="fitted",inventory_kg=float(m),capacity_J_K=float(c),
                  conductance_W_K=float(g),response_s=float(tau),
                  fluid_test_parameter_std_K=np.linalg.norm(data["fluid_jac"][test]@factor,axis=1).tolist(),
                  log_covariance=(factor@factor.T).tolist(),fluid_K=data["fluid"].tolist())
    for k,name in enumerate(("wall","probe")):
        y = data["y"][:,k]
        result[name+"_K"] = y.tolist()
        if valid[:,k].any():
            error = y-measured[:,k]
            result[name+"_test_parameter_std_K"] = (
                np.linalg.norm(data["jac"][test,k]@factor,axis=1)*noise[k]).tolist()
            result[name+"_test_rmse_K"] = float(np.sqrt(np.mean(error[test]**2)))
    return result


def ledger(edges,streams,h_in,table,initial_K,fixed,recorded,t,z,model,item,fit,test):
    """Compare raw, calibrated and forward-model enthalpy with independent storage terms."""
    params = np.log([model[name] for name in ("inventory_kg","capacity_J_K",
                                              "conductance_W_K","response_s")])
    audit = dict(samples=np.union1d(edges,t[(t>edges[0])&(t<edges[-1])]))
    influence = model.pop("_influence",None)
    audit["joint"] = influence is not None
    _history(edges,streams,h_in,table,initial_K,fixed,params,audit,model.get("bath"))
    audit.pop("joint")
    audit.pop("samples")
    gradient = audit.pop("gradient")
    raw = np.asarray(recorded)
    calibrated = np.asarray(item["adjusted_coolant_J"])
    audit.update(raw_log_J=raw,meter_adjusted_J=calibrated,
                 meter_difference_J=raw-calibrated,
                 probe_residual_J=calibrated-audit["sampled_probe_J"],
                 sampling_J=audit["sampled_probe_J"]-audit["continuous_probe_J"],
                 lag_J=audit["continuous_probe_J"]-audit["exported_J"])
    q = audit["exported_J"]
    covariance = np.asarray(model["log_covariance"])
    band = fit["deadband_J"]
    scale = fit["sigma_multiplier"]
    def direction(y,width):
        return np.where(y-width>band,"positive",np.where(y+width< -band,"negative","unresolved"))
    if influence is not None:
        from ._tank_uncertainty import propagate
        joint = propagate(edges,t,z,streams,fixed,table,item,gradient,influence,
                          audit.pop("direct_temperatures"),audit.pop("direct_heat"))
    result = {k:v.tolist() for k,v in audit.items()}
    std = np.sqrt(np.maximum(0,np.sum((gradient@covariance)*gradient,axis=1)))
    result.update(raw_direction=direction(raw,0).tolist(),
                  model_direction=direction(q,scale*std).tolist(),
                  thermal_parameter_std_J=std.tolist(),sigma_multiplier=scale,deadband_J=band)
    for name,indices in (("test",test),("total",list(range(len(q))))):
        totals = {k:float(v[indices].sum()) for k,v in audit.items()}
        sensitivity = gradient[indices].sum(axis=0)
        deviation = float(np.sqrt(max(0,sensitivity@covariance@sensitivity)))
        totals.update(thermal_parameter_std_J=deviation,
                      model_direction=str(direction(totals["exported_J"],scale*deviation)),
                      raw_direction=str(direction(totals["raw_log_J"],0)))
        if influence is not None:
            totals["joint"] = joint(indices,totals,scale,band)
        result[name] = totals
    return result
