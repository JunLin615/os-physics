"""Fit unknown constant meter timestamp corrections against a reference discharge."""
import numpy as np
from scipy.interpolate import PPoly
from scipy.optimize import least_squares

from ._calorimeter_covariance import _summary


def identify(edges, feeds, streams, bounds, reference, whiten, rank_rtol, summary, initial):
    from .calorimetry import _coverage

    n = len(streams)
    if not isinstance(bounds,dict) or set(bounds)!=set(feeds):
        raise ValueError("provide offset_bounds_s for every feed")
    limits = np.asarray([bounds[name] for name in feeds],float)
    if (limits.shape!=(n,2) or not np.isfinite(limits).all()
            or np.any(limits[:,0]>=limits[:,1])):
        raise ValueError("provide increasing offset_bounds_s in seconds")
    basis = []
    for (name,feed),(t,y),(lo,hi) in zip(feeds.items(),streams,limits):
        _coverage([edges[0]-hi,edges[-1]-lo],name,feed["rate"],t)
        line = PPoly(np.vstack((np.diff(y)/np.diff(t),y[:-1])),t,extrapolate=False)
        basis.append((line,line.antiderivative()))

    def evaluate(x):
        gain = x[:n]
        masses,derivatives = [],[]
        for (line,integral),offset in zip(basis,x[n:]):
            shifted = edges-offset
            masses.append(np.diff(integral(shifted)))
            derivatives.append(-np.diff(line(shifted)))
        matrix = np.column_stack(masses)
        return matrix@gain-reference,np.column_stack([matrix,gain*np.column_stack(derivatives)])

    def residual(x):
        return whiten(evaluate(x)[0])

    def jac(x):
        return whiten(evaluate(x)[1])

    lower = np.r_[np.zeros(n),limits[:,0]]
    upper = np.r_[np.full(n,np.inf),limits[:,1]]
    center = limits.mean(axis=1)
    if initial is not None:
        if not isinstance(initial,dict) or set(initial)!=set(feeds):
            raise ValueError("supply starting offsets for each feed")
        center = np.array([initial[key] for key in feeds],float)
        if (center.shape!=(n,) or not np.isfinite(center).all() or np.any(center<limits[:,0])
                or np.any(center>limits[:,1])):
            raise ValueError("starting offsets must lie inside bounds")
    start = np.r_[np.ones(n),center]
    fit = least_squares(residual,start,jac=jac,bounds=(lower,upper),x_scale="jac")
    error,gradient = evaluate(fit.x)
    u,s,v = np.linalg.svd(fit.jac,full_matrices=False)
    rank = int(np.sum(s>rank_rtol*s[0]))
    summary.update(rank=rank,singular_values=s.tolist(),chi_square=float(fit.fun@fit.fun))
    if not fit.success:
        return dict(summary,status="not_converged")
    if rank<2*n:
        return dict(summary,status="rank_deficient")
    if fit.active_mask.any():
        return dict(summary,status="bound_hit")
    factor = v.T/s
    return dict(summary,status="fitted",gains=fit.x[:n].tolist(),offsets_s=fit.x[n:].tolist(),
                parameter_covariance=(factor@factor.T).tolist(),in_minus_out_kg=error.tolist(),
                mass_jacobian=gradient.tolist())


def propagate(edges, feeds, outlet, table, shifts, clocks, fit):
    from .calorimetry import _integrate
    energy,derivatives = [],[]
    for (name,feed),offset in zip(feeds.items(),fit["offsets_s"]):
        settings = dict(clocks.get("feeds",{}).get(name,{}),outlet=clocks.get("outlet",{}))
        rate = dict(settings.get("rate",{}))
        rate["offset_s"] = rate.get("offset_s",0)+offset
        settings["rate"] = rate
        channels = dict(inlet=feed["inlet"],outlet=outlet,rate=feed["rate"])
        result = _integrate(edges,channels,{},None,table,settings,shifts,name,rate_derivative=True)
        energy.append(result["coolant_J"])
        derivatives.append(result["offset_derivative_J_s"])
    matrix = np.column_stack(energy)
    gradient = np.column_stack([matrix,fit["gains"]*np.column_stack(derivatives)])
    covariance = gradient@fit["parameter_covariance"]@gradient.T
    fit.update(adjusted_coolant_J=(matrix@fit["gains"]).tolist(),
               energy_jacobian=gradient.tolist(),parameter_uncertainty=_summary(covariance))


def search(run, *, test, reserve, offset_starts_s, max_chi_square, max_holdout_rmse_kg, deadband_J, sigma_multiplier):
    """Keep every attempt and envelope the heat across surviving starts."""
    if (not isinstance(offset_starts_s,list) or len(offset_starts_s)<2
            or any(type(x) not in (int,float) or not 0<=x<np.inf
                   for x in (max_chi_square,max_holdout_rmse_kg,deadband_J,sigma_multiplier))):
        raise ValueError("provide multiple starts and nonnegative finite search thresholds")
    attempts = []
    for i,start in enumerate(offset_starts_s):
        if not isinstance(start,dict):
            raise ValueError(f"start {i} requires named offsets")
        try:
            attempt = run(start)
        except (ValueError,TypeError) as exc:
            raise ValueError(f"start {i}: {exc}") from exc
        if test:
            attempt.update(holdout=list(reserve),test_intervals=test)
            if attempt["status"]=="fitted":
                errors = np.asarray(attempt["in_minus_out_kg"])
                attempt["holdout_rmse_kg"] = float(np.sqrt(np.mean(errors[list(reserve)]**2)))
                attempt["test_rmse_kg"] = float(np.sqrt(np.mean(errors[test]**2)))
                combined = np.asarray(attempt["holdout_covariance_kg2"])
                n = len(reserve)
                attempt["holdout_covariance_kg2"] = combined[:n,:n].tolist()
                attempt["test_covariance_kg2"] = combined[n:,n:].tolist()
                attempt["holdout_test_covariance_kg2"] = combined[:n,n:].tolist()
        attempts.append(dict(start_s=start,**attempt))
    training = [i for i,a in enumerate(attempts)
                if a["status"]=="fitted" and a["chi_square"]<=max_chi_square]
    retained = [i for i in training if attempts[i]["holdout_rmse_kg"]<=max_holdout_rmse_kg]

    def envelope(indices):
        if not indices:
            return dict(indices=[],status="no_accepted_start")
        means = []
        widths = []
        for i in indices:
            fit = attempts[i]
            q = fit["adjusted_coolant_J"]
            u = fit["parameter_uncertainty"]
            means.append([*q,sum(q)])
            widths.append([*u["std_J"],u["total_std_J"]])
        half = sigma_multiplier*np.array(widths)
        low = np.min(means-half,axis=0)
        high = np.max(means+half,axis=0)
        labels = np.where(low>deadband_J,"positive",
                          np.where(high< -deadband_J,"negative","unresolved"))
        return dict(indices=indices,status="evaluated",lower_J=low.tolist(),upper_J=high.tolist(),
                    direction=labels.tolist())

    return dict(status="multiple_starts",attempts=attempts,training=envelope(training),
                validated=envelope(retained),max_chi_square=max_chi_square,
                max_holdout_rmse_kg=max_holdout_rmse_kg,deadband_J=deadband_J,
                sigma_multiplier=sigma_multiplier)
