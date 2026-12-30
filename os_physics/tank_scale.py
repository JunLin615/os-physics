"""Separate common meter drift, mass and energy scales in repeated bath runs."""
import json
import sys

import numpy as np
from scipy.optimize import least_squares
from scipy.linalg import solve_triangular

from ._fluid import Fluid
from ._tank_wall import _history


def _meter_root(correlation, count):
    """Total readings first, followed by direct wall readings."""
    c = np.asarray(correlation,float)
    if (not count or c.shape!=(count,count) or not np.isfinite(c).all()
            or not np.allclose(c,c.T,atol=1e-12,rtol=0)
            or not np.allclose(np.diag(c),1.,atol=1e-12,rtol=0)):
        raise ValueError("power_correlation must be symmetric with unit diagonal for all readings")
    try:
        return np.linalg.cholesky(.5*c+.5*c.T)
    except np.linalg.LinAlgError as exc:
        raise ValueError("power_correlation must be positive definite") from exc


def _references(fit, prefix, rows):
    """Append known reference power, indicated power and sigma (all W)."""
    key = prefix+"references_W"
    if key not in fit:
        return rows
    ref = np.asarray(fit[key],float)
    if (rows is None or ref.ndim!=2 or ref.shape[1]!=3 or not len(ref)
            or not np.isfinite(ref).all() or np.any(ref[:,0]<0) or np.any(ref[:,2]<=0)):
        raise ValueError(f"{key} needs a meter and rows of nonnegative known W, indicated W, positive sigma W")
    # First two columns of run rows only serve as indices before concatenation.
    return np.vstack((rows,np.pad(ref,((0,0),(1,0)))))


def _indications(x, gain_index, rows, predicted, jac):
    """Add reference rows and apply gain before the additive baseline."""
    count = len(rows)-len(predicted)
    if count:
        predicted = np.r_[predicted,rows[-count:,1]]
    j = np.pad(jac,((0,count),(0,len(x)-jac.shape[1])))
    if gain_index is not None:
        gain = np.exp(x[gain_index])
        predicted = predicted*gain
        j *= gain
        j[:,gain_index] = predicted
    return (predicted-rows[:,2])/rows[:,3],j/rows[:,3,None]


def _meter_design(fit, total, wall, root):
    """Whiten and factor additive zero and drift columns once per fit."""
    n = len(total)+(0 if wall is None else len(wall))
    columns = {}
    for prefix, rows, start in [("", total, 0), ("wall_", wall, len(total))]:
        key = "fit_"+prefix+"zero"
        enabled = fit.get(key, False)
        if type(enabled) is not bool or (enabled and (rows is None or not len(rows))):
            raise ValueError(f"{key} must be boolean and needs power readings when enabled")
        time = prefix+"meter_time_s"
        breaks = prefix+"drift_breaks_s"
        if breaks in fit and time not in fit:
            raise ValueError(f"{breaks} requires {time}")
        if not enabled:
            if time in fit:
                raise ValueError(f"{time} requires {key}")
            continue
        sl = slice(start,start+len(rows))
        zero = np.zeros(n)
        zero[sl] = 1./rows[:,3]
        columns[prefix+"zero_W"] = zero
        if time in fit:
            t = np.asarray(fit[time],float)
            if t.shape!=(len(rows),) or not np.isfinite(t).all() or np.ptp(t)==0:
                raise ValueError(f"{time} needs distinct finite times spanning the readings")
            drift = np.zeros(n)
            drift[sl] = t/rows[:,3]
            columns[prefix+"drift_W_s"] = drift
            if breaks in fit:
                knots = np.asarray(fit[breaks],float)
                if (knots.ndim!=1 or not len(knots) or not np.isfinite(knots).all()
                        or np.any(np.diff(knots)<=0) or knots[0]<=t.min() or knots[-1]>=t.max()):
                    raise ValueError(f"{breaks} must increase strictly inside the reading span")
                for index,knot in enumerate(knots):
                    hinge = np.zeros(n)
                    hinge[sl] = np.maximum(t-knot,0.)/rows[:,3]
                    columns[f"{prefix}drift_change_{index}_W_s"] = hinge
    if not columns:
        return [], None, None
    design = np.column_stack(list(columns.values()))
    if root is not None:
        design = solve_triangular(root,design,lower=True)
    scales = np.linalg.norm(design,axis=0)
    if not np.all((scales>0)&np.isfinite(scales)):
        raise ValueError("meter baseline precision out of range")
    scaled = design/scales
    if np.linalg.matrix_rank(scaled)<len(columns):
        raise ValueError("meter baselines are numerically dependent, recenter the reading times")
    q, r = np.linalg.qr(scaled,mode="reduced")
    inverse = solve_triangular(r,np.eye(len(columns)))/scales[:,None]
    return list(columns), q, inverse


def _wall_residual(x,eta_end,electrical,weights,split,value,sigma):
    """Wall meter model P η s with log-knot derivatives."""
    deposited = electrical[:,None]*weights*np.exp(x[7:eta_end])
    shares = split*np.exp(x[eta_end:])
    net = deposited.sum(axis=1)
    fraction = shares.sum(axis=1)
    jac = np.zeros((len(net),len(x)))
    jac[:,7:eta_end] = deposited*fraction[:,None]
    jac[:,eta_end:] = shares*net[:,None]
    return (net*fraction-value)/sigma,jac/sigma[:,None]


def solve(*,source,fluid,times_s,initial_K,inlet_K,rates_kg_s,sigma_K,training,holdout,
          drift_shape,bounds,inventory_kg=None,rtol=1e-8,anchor_scenarios=None,efficiency_fit=None,
          return_power_response=False, return_log_parameters=False, return_fit_trace=False):
    """Fit observable combinations with optional exact liquid inventory and heater."""
    if type(return_fit_trace) is not bool:
        raise ValueError("return_fit_trace must be boolean")
    if type(return_log_parameters) is not bool:
        raise ValueError("return_log_parameters must be boolean")
    table = Fluid(**fluid)
    t = np.asarray(times_s,float)
    if not isinstance(source,str) or not source.strip() or not 0<rtol<1:
        raise ValueError("provide source and fractional rank tolerance")
    if t.ndim!=1 or len(t)<2 or not np.isfinite(t).all() or np.any(np.diff(t)<=0):
        raise ValueError("provide finite increasing times_s")
    if inventory_kg is not None and (type(inventory_kg) not in (int,float) or not 0<inventory_kg<np.inf):
        raise ValueError("require positive finite inventory_kg")
    inlet = np.asarray(inlet_K,float)
    rates = np.asarray(rates_kg_s,float)
    shape = np.asarray(drift_shape,float)
    if (inlet.ndim!=1 or not inlet.size or rates.shape!=(len(inlet),len(t))
            or not np.isfinite(rates).all() or np.any(rates<0)
            or shape.shape!=t.shape or not np.isfinite(shape).all()):
        raise ValueError("provide nonnegative inlet rates and a finite common drift_shape per knot")
    if not isinstance(training,list) or not training or np.ndim(initial_K)!=0:
        raise ValueError("provide training runs and a scalar initial_K")
    runs = training+[holdout]
    baths = np.asarray([r["bath_K"] for r in runs],float)
    temps = np.r_[initial_K,inlet,baths]
    if baths.shape!=(len(runs),) or not np.all((temps>=table.t[0])&(temps<=table.t[-1])):
        raise ValueError("initial, inlet and bath temperatures must lie in table")
    dt = np.diff(t)
    power = np.asarray([r.get("heater_W",np.zeros_like(dt)) for r in runs],float)
    if power.shape!=(len(runs),len(dt)) or not np.isfinite(power).all() or np.any(power<0):
        raise ValueError("supply nonnegative finite heater_W per interval")
    # Optional fractions of electrical power. The remainder leaves the apparatus.
    def fractions(name,default):
        values = np.asarray([r.get(name,np.full_like(dt,default)) for r in runs],float)
        if values.shape!=power.shape or not np.isfinite(values).all() or np.any((values<0)|(values>1)):
            raise ValueError(f"supply {name} between zero and one per interval")
        return values

    efficiency = fractions("heater_efficiency",1.)
    wall_share = fractions("wall_share",0.)
    split = None
    electrical = power
    if efficiency_fit is not None:
        if anchor_scenarios is not None or any("heater_efficiency" in r for r in runs):
            raise ValueError("efficiency_fit replaces prescribed efficiency and power scenarios")
        def basis(key):
            rows = np.asarray(efficiency_fit[key],float)
            if (rows.ndim!=3 or rows.shape[:2]!=power.shape or not rows.shape[2]
                    or np.any(rows<0) or not np.isfinite(rows).all()
                    or not np.allclose(rows.sum(axis=2),1.,atol=1e-12,rtol=0)):
                raise ValueError(f"require nonnegative {key} summing to one per run and interval")
            return rows/rows.sum(axis=2,keepdims=True)

        weights = basis("weights")
        if "wall_weights" in efficiency_fit:
            if any("wall_share" in r for r in runs):
                raise ValueError("wall_weights replaces prescribed wall_share")
            split = basis("wall_weights")
        def readings(key):
            rows = np.asarray(efficiency_fit[key],float)
            if rows.shape==(0,):
                rows = rows.reshape(0,4)
            if (rows.ndim!=2 or rows.shape[1]!=4 or not np.isfinite(rows).all()
                    or np.any(rows[:,:2]%1) or np.any(rows[:,:2]<0)
                    or np.any(rows[:,:2]>=power.shape) or np.any(rows[:,3]<=0)):
                raise ValueError(f"supply run, interval, deposited W, positive sigma W per reading in {key}")
            return rows

        meters = readings("readings")
        wall_meters = readings("wall_readings") if "wall_readings" in efficiency_fit else None
        if wall_meters is not None:
            if split is None:
                raise ValueError("wall_readings requires wall_weights")
            wi,wj = wall_meters[:,:2].astype(int).T
        ri,ti = meters[:,:2].astype(int).T
        meters = _references(efficiency_fit,"",meters)
        wall_meters = _references(efficiency_fit,"wall_",wall_meters)
        count = len(meters)+(0 if wall_meters is None else len(wall_meters))
        root = (_meter_root(efficiency_fit["power_correlation"],count)
                if "power_correlation" in efficiency_fit else None)
        baselines, q, inverse = _meter_design(efficiency_fit,meters,wall_meters,root)
        if not electrical[:-1].any():
            raise ValueError("efficiency_fit requires training heat")
        # Use unit efficiency for the conservative table-domain test.
    power = electrical*efficiency
    wall_power = power*wall_share
    liquid_power = power-wall_power
    heated = bool(power[:-1].any())
    if not heated and power[-1].any():
        raise ValueError("heated holdout requires heater excitation during training")
    if anchor_scenarios is not None:
        if not heated or inventory_kg is None:
            raise ValueError("anchor_scenarios require both weighing and heating")
        anchors = np.asarray(anchor_scenarios,float)
        if (anchors.ndim!=2 or anchors.shape[1]!=3 or not np.isfinite(anchors).all()
                or np.any(anchors<=0) or not np.isclose(anchors[:,0].sum(),1.,atol=1e-12,rtol=0)):
            raise ValueError("provide positive probability, mass and power factors with probabilities summing to one")
    y = np.asarray([[r["wall_K"],r["probe_K"]] for r in runs],float)
    sigma = np.asarray(sigma_K,float)
    if (y.shape!=(len(runs),2,len(dt)) or sigma.shape!=(2,)
            or not np.isfinite(y).all() or not np.isfinite(sigma).all()
            or np.any(y<=0) or np.any(sigma<=0)):
        raise ValueError("provide positive wall and probe observations and sigma_K")
    y = y.transpose(0,2,1)
    names = ["inventory_over_f_kg","capacity_over_fk_J_K","exchange_over_fk_W_K",
             "response_s","loss_over_fk_W_K","drift_gain"]
    if heated:
        names.append("heat_scale_fk")
    if efficiency_fit is not None:
        names.extend(f"eta_{j}" for j in range(weights.shape[2]))
        eta_end = 7+weights.shape[2]
        if split is not None:
            names.extend(f"share_{j}" for j in range(split.shape[2]))
    physical = len(names)
    gain_indices = {}
    if efficiency_fit is not None:
        for key,rows in [("meter_gain",meters),("wall_meter_gain",wall_meters)]:
            if key in bounds:
                if rows is None or not len(rows):
                    raise ValueError(f"{key} requires readings")
                gain_indices[key] = len(names)
                names.append(key)
    if set(bounds)!=set(names):
        raise ValueError(f"bounds must cover {names}")
    limits = np.asarray([bounds[k] for k in names],float)
    if (limits.shape!=(len(names),2) or np.any(limits<=0) or not np.isfinite(limits).all()
            or np.any(limits[:,1]<=limits[:,0])):
        raise ValueError("provide positive increasing bounds")
    if np.any(limits[7:physical,1]>1):
        raise ValueError("efficiency bounds and wall share bounds must not exceed one")
    lo,hi = np.log(limits.T)
    with np.errstate(over="ignore"):
        gains = np.exp(np.outer([lo[5],hi[5]],shape))
        extreme = rates*np.max(gains,axis=0)
    if np.any(gains<=0) or not np.isfinite(gains).all() or not np.isfinite(extreme).all():
        raise ValueError("drift_shape and drift bounds exceed flow range")
    h = table.enthalpy(inlet)
    if heated:
        # Bound the wall above the table ceiling by its worst forced
        # steady excess when liquid is at the ceiling. This holds over
        # the whole run, including intervals after the heater turns off.
        margin = (table.enthalpy(table.t[-1])-h)@rates
        margin *= np.min(gains,axis=0)*limits[6,0]
        high_wall,high_liquid = wall_power,liquid_power
        if split is not None:
            # Maximize each source separately for the table-domain guard.
            high_wall = power*(split@limits[eta_end:physical,1])
            high_liquid = power*(1-split@limits[eta_end:physical,0])
        excess = np.maximum(0.,high_wall.max(axis=1)/limits[6,0]
                            -limits[4,0]*(table.t[-1]-baths))/(limits[2,0]+limits[4,0])
        demand = high_liquid+limits[6,0]*limits[2,1]*excess[:,None]
        if np.any(demand>np.minimum(margin[:-1],margin[1:])):
            raise ValueError("heater may leave fluid table across search bounds")

    args = (t,[(t,r) for r in rates],h,table,float(initial_K),np.r_[np.ones(len(h)),np.zeros(len(h))])

    def deposits(x):
        parts = weights*np.exp(x[7:eta_end])
        eta = parts.sum(axis=2)
        net = electrical*eta
        tangent = parts/eta[:,:,None]
        if split is None:
            return net*(1-wall_share),net*wall_share,tangent,None
        contributions = split*np.exp(x[eta_end:physical])
        share = contributions.sum(axis=2)
        # Sensitivities in the common [log eta, log share] column order.
        tangent = np.pad(tangent,((0,0),(0,0),(0,split.shape[2])))
        moved = np.pad(contributions,((0,0),(0,0),(weights.shape[2],0)))
        return net*(1-share),net*share,tangent,moved

    def forward(i,x,audit=None):
        liquid_q,wall_q,tangent,moved = liquid_power,wall_power,None,None
        if efficiency_fit is not None:
            liquid_q,wall_q,tangent,moved = deposits(x)
        bath = dict(temperature_K=baths[i],conductance_W_K=np.exp(x[4]))
        return _history(*args,x[:physical],audit=audit,bath=bath,drift=shape,
                        heater=liquid_q[i] if heated else None,
                        wall_heater=wall_q[i] if heated else None,
                        log_power_jac=tangent[i] if tangent is not None else None,
                        wall_share_jac=moved[i] if moved is not None else None)

    cache = {}
    trace = []
    def evaluate(x):
        if not np.array_equal(x,cache.get("x")):
            residual,jac = [],[]
            for i in range(len(training)):
                _,pred,j,_ = forward(i,x)
                residual.append(((pred-y[i])/sigma).ravel())
                jac.append(np.pad((j/sigma[None,:,None]).reshape(-1,physical),((0,0),(0,len(names)-physical))))
            if efficiency_fit is not None:
                parts = electrical[ri,ti,None]*weights[ri,ti]*np.exp(x[7:eta_end])
                r,j = _indications(x,gain_indices.get("meter_gain"),meters,
                                   parts.sum(axis=1),np.pad(parts,((0,0),(7,0))))
                if wall_meters is not None:
                    wall,derivative = _wall_residual(x[:physical],eta_end,electrical[wi,wj],
                                                      weights[wi,wj],split[wi,wj],
                                                      np.zeros(len(wi)),np.ones(len(wi)))
                    wall_r,wall_j = _indications(x,gain_indices.get("wall_meter_gain"),
                                                 wall_meters,wall,derivative)
                    r = np.concatenate((r,wall_r))
                    j = np.vstack((j,wall_j))
                if root is not None:
                    r = solve_triangular(root,r,lower=True)
                    j = solve_triangular(root,j,lower=True)
                if baselines:
                    # Profile in whitened coordinates, including both Jacobian blocks.
                    qr, qj = q.T@r, q.T@j
                    cache["offsets"] = -inverse@qr
                    cache["offset_gradients"] = -inverse@qj
                    r = r-q@qr
                    j = j-q@qj
                residual.append(r)
                jac.append(j)
            cache.update(x=x.copy(),r=np.concatenate(residual),j=np.vstack(jac))
            if return_fit_trace:
                trace.append(dict(log_parameters=x.tolist(), residual=cache["r"].tolist(),
                                  jacobian=cache["j"].tolist()))
        return cache

    sol = least_squares(lambda x:evaluate(x)["r"],(lo+hi)/2,jac=lambda x:evaluate(x)["j"],
                        bounds=(lo,hi),max_nfev=50)
    _,s,vh = np.linalg.svd(sol.jac,full_matrices=False)
    rank = int(np.sum(s>rtol*max(1.,s[0])))
    candidate = dict(zip(names,np.exp(sol.x).tolist()))
    report = dict(source=source,parameter_order=names,rank=rank,singular_values=s.tolist(),
                  chi_square=float(sol.fun@sol.fun),observations=int(sol.fun.size))
    if return_fit_trace:
        # Snapshot before post-fit diagnostics can trigger another evaluation.
        report["fit_trace"] = dict(evaluations=trace.copy(), solution=sol.x.tolist(),
                                   status=int(sol.status), active_bounds=sol.active_mask.tolist())
    if efficiency_fit is not None:
        start = len(training)*2*len(dt)
        if root is not None:
            report.update(power_residual_basis="Cholesky innovations, total then wall",
                          joint_power_chi_square=float(sol.fun[start:]@sol.fun[start:]))
        residual = sol.fun[start:start+len(meters)]
        if wall_meters is not None:
            wall_r = sol.fun[start+len(meters):]
            report.update(wall_power_residual_sigma=wall_r.tolist(),
                          wall_power_chi_square=float(wall_r@wall_r))
        report.update(power_residual_sigma=residual.tolist(),power_chi_square=float(residual@residual))
        if baselines:
            report["effective_observations"] = report["observations"]-len(baselines)
            for key,value in zip(baselines,evaluate(sol.x)["offsets"]):
                report["profiled_"+key] = float(value)
    if not sol.success or rank<len(names) or sol.active_mask.any():
        return dict(report,status="unresolved",candidate=candidate,termination=sol.message,
                    active_bounds=[n for n,a in zip(names,sol.active_mask) if a])
    if return_log_parameters:
        report["log_parameters"] = sol.x.tolist()
    factor = vh.T/s
    if efficiency_fit is not None and baselines:
        propagated = cache["offset_gradients"]@factor
        covariance = inverse@inverse.T+propagated@propagated.T
        # Joint square root for downstream indication contrasts. The last
        # columns carry baseline noise conditional on the log parameters.
        report["joint_order"] = ["log_"+k for k in names]+baselines
        report["joint_factor"] = np.block([
            [factor, np.zeros((len(names), len(baselines)))],
            [propagated, inverse],
        ]).tolist()
        if baselines!=["zero_W"]:
            report.update(baseline_order=baselines,baseline_covariance=covariance.tolist())
        for key,std in zip(baselines,np.sqrt(np.diag(covariance))):
            report[key.replace("_W","_std_W")] = float(std)
    if return_power_response:
        if efficiency_fit is None:
            raise ValueError("power response requires efficiency_fit")
        # Columns act on unit Cholesky innovations, with temperatures fixed.
        response = factor @ (sol.jac[start:] @ factor).T
        if baselines:
            baseline_response = cache["offset_gradients"] @ response + inverse @ q.T
            response = np.vstack([response, baseline_response])
        report["power_response"] = response.tolist()
    audit = dict(samples=t)
    liquid,pred,_,_ = forward(-1,sol.x,audit)
    if efficiency_fit is not None:
        liquid_power,wall_power,_,moved = deposits(sol.x)
        power = liquid_power+wall_power
        report["efficiency"] = (weights@np.exp(sol.x[7:eta_end])).tolist()
        if split is not None:
            report["wall_share"] = (split@np.exp(sol.x[eta_end:physical])).tolist()
            report["wall_share_std"] = np.linalg.norm(moved@factor[7:physical],axis=2).tolist()
    rmse = np.sqrt(np.mean((pred-y[-1])**2,axis=0))
    hold = dict(fluid_K=liquid.tolist(),wall_K=pred[:,0].tolist(),probe_K=pred[:,1].tolist(),
                wall_rmse_K=float(rmse[0]),probe_rmse_K=float(rmse[1]))
    drift = np.exp(shape*sol.x[5])
    report.update(status="fitted",parameters=candidate,log_covariance=(factor@factor.T).tolist(),
                  relative_gain=drift.tolist(),holdout=hold,flow_resolved=inventory_kg is not None,
                  heat_resolved=heated)
    if inventory_kg is not None:
        f = inventory_kg/candidate["inventory_over_f_kg"]
        gain = f*drift
        report.update(flow_scale_f=f,rates_kg_s=(rates*gain).tolist(),
                      gain_std=(gain*np.linalg.norm(shape[:,None]*factor[5]-factor[0],axis=1)).tolist())
        if heated:
            report["cp_scale_k"] = candidate["heat_scale_fk"]/f
    scale = candidate.get("heat_scale_fk",1.)
    keys = ("exported_J","bath_loss_J","liquid_storage_J","wall_storage_J","imbalance_J")
    heat = {k:(scale*audit[k]).tolist() for k in keys}
    grad = np.array([audit[k].sum(axis=0) for k in ("gradient","bath_gradient")])
    if heated:
        heat["total_exported_J"] = sum(heat["exported_J"])
        grad[:,6] += [audit[k].sum() for k in keys[:2]]
        heat["heater_J"] = (power[-1]*dt).tolist()
    if efficiency_fit is not None or any("heater_efficiency" in r or "wall_share" in r for r in runs):
        hold["input_J"] = dict(electrical=(electrical[-1]*dt).tolist(),
                               liquid=(liquid_power[-1]*dt).tolist(),wall=(wall_power[-1]*dt).tolist(),
                               bypass=((electrical[-1]-power[-1])*dt).tolist())
    projection = scale*grad@factor[:physical]
    heat["export_loss_covariance_J2"] = (projection@projection.T).tolist()
    hold["heat" if heated else "heat_over_fk"] = heat
    if anchor_scenarios is not None:
        k = report["cp_scale_k"]
        nominal = np.array([f,k,sum(heat["exported_J"]),sum(heat["bath_loss_J"]),sum(heat["heater_J"])])
        jac = np.vstack([-f*factor[0],k*(factor[6]+factor[0]),projection,np.zeros(len(names))])
        report["anchors"] = _anchors(anchors,nominal,jac,gain,report["gain_std"])
    return report


def _anchors(anchors,nominal,jac,gain,gain_std):
    """Scale the conditional means and their correlated fit errors together."""
    weights,mass,power = anchors.T
    # A change in actual liquid inventory scales all flows. A change
    # in deposited power scales all heat terms. Temperatures are invariant.
    scale = np.column_stack([mass,power/mass,power,power,power])
    rows = nominal*scale
    mean = weights@rows
    centered = rows-mean
    between = (centered.T*weights)@centered
    within = (jac@jac.T)*((scale.T*weights)@scale)
    mass_mean = weights@mass
    gain_var = (weights@mass**2)*np.square(gain_std)+(weights@(mass-mass_mean)**2)*gain**2
    return dict(order=["flow_scale_f","cp_scale_k","exported_J","bath_loss_J","heater_J"],
                scenarios=anchors.tolist(),values=rows.tolist(),mean=mean.tolist(),
                within_covariance=within.tolist(),between_covariance=between.tolist(),
                covariance=(within+between).tolist(),gain_mean=(mass_mean*gain).tolist(),
                gain_std=np.sqrt(gain_var).tolist())


if __name__=="__main__":
    try:
        print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
    except (ValueError,KeyError,TypeError) as exc:
        sys.exit(f"invalid scale study: {exc}")
