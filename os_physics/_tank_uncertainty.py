"""Local shared sensor and fitted-meter errors in the stirred tank ledger."""
import numpy as np
from scipy.sparse import csr_matrix
from ._calorimeter_covariance import _weights


def _outlet(edges,t,z,streams,table,fixed,sigma):
    """Integrate rate times cp times each probe interpolation basis."""
    n = len(streams)
    times = [s+offset for (s,_),offset in zip(streams,fixed[n:])]
    cuts = [edges,*times,t]
    for a,b,lo,hi in zip(t,t[1:],z,z[1:]):
        if lo!=hi:
            inside = table.t[(table.t>min(lo,hi)) & (table.t<max(lo,hi))]
            cuts.append(a+(b-a)*(inside-lo)/(hi-lo))
    grid = np.unique(np.concatenate(cuts))
    grid = grid[(grid>=edges[0])&(grid<=edges[-1])]
    # Each polynomial segment has degree at most three.
    dt = np.diff(grid)
    points = (grid[:-1,None]+dt[:,None]*np.array([.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)])).ravel()
    rate = sum(g*np.interp(points,s,y) for g,s,(_,y) in zip(fixed,times,streams))
    cp = table.enthalpy.derivative()(np.interp(points,t,z))
    gather = csr_matrix((np.repeat(dt/2,2)*rate*cp,np.arange(len(points)),
                         2*np.searchsorted(grid,edges)),shape=(len(edges)-1,len(points)))
    return gather@_weights(t,points,sigma)


def propagate(edges,t,z,streams,fixed,table,item,gradient,influence,temperatures,direct_heat):
    """Return a window summary using the same error coordinates for all outputs."""
    inverse,valid,noise = influence
    nominal = np.repeat([1.,0.],len(streams))
    raw = _outlet(edges,t,z,streams,table,nominal,noise[1])
    adjusted = _outlet(edges,t,z,streams,table,fixed,noise[1])
    calibrated = np.asarray(item["energy_jacobian"])
    mass = np.linalg.pinv(item["whitened_mass_jacobian"],rcond=0.)
    # Refitting log thermal parameters absorbs some of the feed-rate error.
    refit = -inverse@(temperatures/noise[None,:,None])[valid]
    obs,channel = np.nonzero(valid)
    samples = np.searchsorted(t,edges[1:])[obs[channel==1]]

    def summarize(indices,totals,scale,band):
        names = ["raw_log_J","meter_adjusted_J","exported_J"]
        means = np.array([totals[k] for k in names])
        jac = gradient[indices].sum(axis=0)
        meter = calibrated[indices].sum(axis=0)
        direct = direct_heat[indices].sum(axis=0)
        indirect = jac@refit
        observation = jac@inverse
        # Shared temperature measurements enter log integration and fitting.
        probe = np.zeros((3,len(t)))
        probe[0] = np.asarray(raw[indices].sum(axis=0)).ravel()
        probe[1] = np.asarray(adjusted[indices].sum(axis=0)).ravel()
        probe[2,samples] = observation[channel==1]
        wall = np.zeros((3,np.sum(channel==0)))
        wall[2] = observation[channel==0]
        flow = np.vstack([np.zeros_like(meter),meter,direct+indirect])@mass
        covariance = probe@probe.T+wall@wall.T+flow@flow.T
        std = np.sqrt(covariance.diagonal())
        width = scale*std
        direction = np.where(means-width>band,"positive",
                             np.where(means+width< -band,"negative","unresolved"))
        contrast = np.array([[1,0,-1],[0,1,-1]])
        residual = contrast@covariance@contrast.T
        return dict(order=names,covariance_J2=covariance.tolist(),std_J=std.tolist(),
                    direction=direction.tolist(),flow_covariance_J2=(flow@flow.T).tolist(),
                    probe_covariance_J2=(probe@probe.T).tolist(),
                    wall_covariance_J2=(wall@wall.T).tolist(),
                    raw_minus_export_std_J=float(np.sqrt(max(0,residual[0,0]))),
                    adjusted_minus_export_std_J=float(np.sqrt(max(0,residual[1,1]))),
                    direct_flow_std_J=float(np.linalg.norm(direct@mass)),
                    refit_flow_std_J=float(np.linalg.norm(indirect@mass)),
                    combined_flow_std_J=float(np.linalg.norm(flow[2])),
                    export_flow_gradient=(direct+indirect).tolist())
    return summarize


def initial_cases(run,table,nominal,fit,*,source,samples):
    """Re-estimate all four wall parameters at each assumed initial state."""
    if not isinstance(source,str) or not source.strip() or not isinstance(samples,list) or not samples:
        raise ValueError("provide initial_study source and samples")
    states = []
    weights = []
    fields = ("liquid_K","wall_K","probe_K")
    for i,sample in enumerate(samples):
        if not isinstance(sample,dict) or not sample.keys()<=set(fields)|{"probability"}:
            raise ValueError(f"initial sample {i}: check initial temperature names")
        p = sample.get("probability")
        if type(p) not in (int,float) or not 0<p<=1:
            raise ValueError(f"initial sample {i}: require positive probability")
        state = tuple(sample.get(key,nominal) for key in fields)
        if any(type(t) not in (int,float) or not table.t[0]<=t<=table.t[-1] for t in state):
            raise ValueError(f"initial sample {i}: temperatures must lie inside fluid table")
        states.append(state)
        weights.append(p)
    p = np.array(weights,float)
    if abs(p.sum()-1)>1e-12:
        raise ValueError("initial probabilities must sum to one")
    p /= p.sum()
    rows = []
    for i,state in enumerate(states):
        try:
            result = run(state)
        except (ValueError,RuntimeError) as exc:
            raise ValueError(f"initial sample {i}: {exc}") from exc
        row = dict(probability=float(p[i]),**dict(zip(fields,state)))
        for name in ("status","diagnostic","chi_square","inventory_kg","capacity_J_K","conductance_W_K",
                     "response_s","wall_test_rmse_K","probe_test_rmse_K"):
            if name in result:
                row[name] = result[name]
        if result["status"]=="fitted":
            row.update(test=result["ledger"]["test"],total=result["ledger"]["total"])
        rows.append(row)
    summary = dict(source=source,samples=rows)
    if any(row["status"]!="fitted" for row in rows):
        return dict(summary,status="incomplete_fits")
    return _mix(summary,rows,p,fit,"initial_covariance_J2")


def fluid_cases(samples,weights,search):
    """Account for the full scenario mass, including incomplete nested startups."""
    rows = []
    probabilities = []
    failed = 0.
    ambiguous = 0.
    for sample,p in zip(samples,weights):
        attempts = sample["tank"]["attempts"]
        if len(attempts)!=1:
            if attempts:
                ambiguous += p
            else:
                failed += p
            continue
        attempt = attempts[0]
        for state in attempt.get("initial_study",{}).get("samples",[attempt]):
            weight = p*state.get("probability",1.)
            if state["status"]!="fitted":
                failed += weight
                continue
            probabilities.append(weight)
            rows.append(state.get("ledger",state))
    summary = dict(fitted_probability=float(sum(probabilities)),failed_probability=float(failed),
                   ambiguous_probability=float(ambiguous))
    if failed or ambiguous:
        return dict(summary,status="incomplete_fits")
    return _mix(summary,rows,np.array(probabilities),search,"scenario_covariance_J2")


def _mix(summary,rows,p,fit,between_key):
    for key in ("test","total"):
        names = rows[0][key]["joint"]["order"]
        values = np.array([[row[key][name] for name in names] for row in rows])
        mean = p@values
        centered = values-mean
        between = (centered.T*p)@centered
        within = sum(w*np.array(row[key]["joint"]["covariance_J2"]) for w,row in zip(p,rows))
        cov = within+between
        std = np.sqrt(cov.diagonal())
        width = fit["sigma_multiplier"]*std
        band = fit["deadband_J"]
        direction = np.where(mean-width>band,"positive",np.where(mean+width< -band,"negative","unresolved"))
        summary[key] = dict(order=names,mean_J=mean.tolist(),within_covariance_J2=within.tolist(),
                            covariance_J2=cov.tolist(),std_J=std.tolist(),direction=direction.tolist())
        summary[key][between_key] = between.tolist()
    return dict(summary,status="evaluated")
