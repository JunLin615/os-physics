"""Compare independently metered discharge with the sum of supply meters."""
import numpy as np
from scipy.linalg import solve_triangular
from scipy.sparse import csr_matrix

from ._calorimeter_covariance import _summary, _weights


def check(edges, feeds, report, clocks, outlet_probe, table, shifts, *, outlet_rate, fit=None, tank=None):
    from .calorimetry import _channel, _coverage

    clocks = clocks or {}
    t,y = _channel("rate",outlet_rate,True,clocks.get("outlet_rate"))
    gap = _coverage(edges,"outlet_rate",outlet_rate,t)
    streams = [_channel("rate",feed["rate"],True,clocks.get("feeds",{}).get(name,{}).get("rate"))
               for name,feed in feeds.items()]
    knots = np.unique(np.concatenate([edges]+[s[(s>edges[0])&(s<edges[-1])]
                                              for s,_ in streams+[(t,y)]]))
    cuts = np.searchsorted(knots,edges)[:-1]
    outlet = np.interp(knots,t,y)
    rates = np.column_stack([np.interp(knots,s,v) for s,v in streams])
    segment = .5*(outlet[:-1]+outlet[1:])*np.diff(knots)
    reference = np.add.reduceat(segment,cuts)
    masses = np.column_stack([report["feeds"][label]["mass_kg"] for label in feeds])
    result = dict(source=outlet_rate["source"],largest_gap_s=float(gap),
                  outlet_kg=reference.tolist(),feed_order=list(feeds),
                  **_drift(knots,cuts,rates.sum(axis=1)-outlet))
    if tank is not None and (not fit or not fit.get("search",{}).get("test_intervals")):
        raise ValueError("tank requires delay search with separate test_intervals")
    if fit is not None:
        options = dict(fit)
        search_spec = options.pop("search",None)

        def run(initial):
            item = _fit(reference,masses,rates,outlet,knots,cuts,report,t,
                        edges,feeds,streams,initial,**options)
            if "offsets_s" in item:
                from ._meter_delay import propagate
                propagate(edges,feeds,outlet_probe,table,shifts,clocks,item)
            return item

        if search_spec is None:
            result["fit"] = run(None)
        else:
            from ._meter_delay import search
            if options.get("offset_bounds_s") is None or not options.get("holdout"):
                raise ValueError("search requires offset_bounds_s and holdout intervals")
            search_spec = dict(search_spec)
            test = search_spec.pop("test_intervals",[])
            reserve = options["holdout"]
            if test:
                if not isinstance(test,list):
                    raise ValueError("test_intervals requires a list")
                options["holdout"] = [*reserve,*test]
            result["fit"] = search(run,test=test,reserve=reserve,**search_spec)
            if tank is not None:
                from ._tank_validation import validate
                result["tank"] = validate(edges,feeds,streams,outlet_probe,table,shifts,clocks,
                                          result["fit"],reserve,test,report["coolant_J"],**tank)
    return result


def _drift(t, cuts, difference):
    # The integral is quadratic per segment. Include interior zero-flow
    # differences so opposite errors within a report cannot hide excursions.
    dt = np.diff(t)
    segment = .5*(difference[:-1]+difference[1:])*dt
    drift = np.r_[0.,np.cumsum(segment)]
    i = np.where(difference[:-1]*difference[1:]<0)[0]
    offset = dt[i]*difference[i]/(difference[i]-difference[i+1])
    values = np.r_[drift,drift[i]+.5*difference[i]*offset]
    times = np.r_[t,t[i]+offset]
    peak = np.argmax(np.abs(values))
    return dict(in_minus_out_kg=np.add.reduceat(segment,cuts).tolist(),
                peak_signed_drift_kg=float(values[peak]),peak_time_s=float(times[peak]))


def _fit(reference,masses,rates,outlet,knots,cuts,report,t,edges,feeds,streams,initial,*,source,sigma_kg=None,
         sample_sigma_kg_s=0,holdout=(),rank_rtol=1e-10,offset_bounds_s=None):
    if not isinstance(source,str) or not source.strip():
        raise ValueError("provide a source for the gain fit")
    sigma = np.asarray(0 if sigma_kg is None else sigma_kg,float)
    if (sigma.shape not in [(),reference.shape] or not np.isfinite(sigma).all()
            or (sigma_kg is not None and np.any(sigma<=0))
            or type(sample_sigma_kg_s) not in (int,float) or not np.isfinite(sample_sigma_kg_s)
            or sample_sigma_kg_s<0 or (sigma_kg is None and sample_sigma_kg_s==0)
            or type(rank_rtol) not in (int,float) or not 0<rank_rtol<1):
        raise ValueError("check sigma_kg, sample_sigma_kg_s and relative rank threshold")
    sigma = np.broadcast_to(sigma,reference.shape)
    if sample_sigma_kg_s:
        cov = np.diag(sigma**2)
        # Trapezoidal integration of linear interpolation basis functions.
        weights = _weights(t,knots,sample_sigma_kg_s)
        segments = (weights[1:]+weights[:-1]).multiply(.5*np.diff(knots)[:,None])
        count = len(knots)-1
        combine = csr_matrix((np.ones(count),np.arange(count),np.r_[cuts,count]),
                             shape=(len(cuts),count))
        columns = combine@segments
        cov += (columns@columns.T).toarray()
    train = np.ones(len(reference),bool)
    for i in holdout:
        if type(i) is not int or not 0<=i<len(train) or not train[i]:
            raise ValueError("holdout indices must be valid and unique")
        train[i] = False
    summary = dict(source=source,holdout=list(holdout))
    if not train.any():
        raise ValueError("reserve training intervals for the gain fit")
    if sample_sigma_kg_s:
        summary["outlet_covariance_kg2"] = cov.tolist()
        training_cov = cov[np.ix_(train,train)]
        if np.linalg.matrix_rank(training_cov)<train.sum():
            return dict(summary,status="singular_mass_covariance")
        try:
            lower = np.linalg.cholesky(training_cov)
        except np.linalg.LinAlgError:
            return dict(summary,status="singular_mass_covariance")
        design = solve_triangular(lower,masses[train],lower=True)
        target = solve_triangular(lower,reference[train],lower=True)
    else:
        design = masses[train]/sigma[train,None]
        target = reference[train]/sigma[train]
    if offset_bounds_s is not None:
        from ._meter_delay import identify
        def whiten(x):
            if sample_sigma_kg_s:
                return solve_triangular(lower,x[train],lower=True)
            return x[train]/(sigma[train,None] if x.ndim==2 else sigma[train])
        result = identify(edges,feeds,streams,offset_bounds_s,reference,whiten,rank_rtol,summary,initial)
        if result["status"]=="fitted" and holdout:
            errors = np.asarray(result["in_minus_out_kg"])[~train]
            result["holdout_rmse_kg"] = float(np.sqrt(np.mean(errors**2)))
            jac = np.asarray(result["mass_jacobian"])
            param = np.asarray(result["parameter_covariance"])
            result["whitened_mass_jacobian"] = whiten(jac).tolist()
            held = jac[list(holdout)]
            if sample_sigma_kg_s:
                shared = cov[np.ix_(train,list(holdout))]
                cross = held@param@whiten(jac).T@solve_triangular(lower,shared,lower=True)
                extra = cov[np.ix_(list(holdout),list(holdout))]-cross-cross.T
            else:
                extra = np.diag(sigma[list(holdout)]**2)
            result["holdout_covariance_kg2"] = (held@param@held.T+extra).tolist()
        return result
    u,s,v = np.linalg.svd(design,full_matrices=False)
    rank = int(np.sum(s>rank_rtol*s[0])) if len(s) else 0
    summary.update(rank=rank,singular_values=s.tolist())
    if rank<masses.shape[1]:
        return dict(summary,status="rank_deficient")
    factor = v.T/s
    gains = factor@(u.T@target)
    if np.any(gains<=0):
        return dict(summary,status="nonpositive_gain")
    energy = np.column_stack([r["coolant_J"] for r in report["feeds"].values()])
    residual = masses@gains-reference
    if holdout and sample_sigma_kg_s:
        # A shared discharge sample can enter both training and held-out readings.
        sensitivity = solve_triangular(lower.T,u@factor.T).T
        difference = np.zeros((len(holdout),len(reference)))
        difference[np.arange(len(holdout)),list(holdout)] = -1
        difference[:,train] += masses[list(holdout)]@sensitivity
        summary["holdout_covariance_kg2"] = (difference@cov@difference.T).tolist()
    elif holdout:
        held = masses[list(holdout)]@factor
        summary["holdout_covariance_kg2"] = (held@held.T+np.diag(sigma[list(holdout)]**2)).tolist()
    propagated = energy@factor
    return dict(summary,status="fitted",gains=gains.tolist(),gain_covariance=(factor@factor.T).tolist(),
                chi_square=float(np.sum((design@gains-target)**2)),
                holdout_rmse_kg=float(np.sqrt(np.mean(residual[~train]**2))) if holdout else None,
                gain_uncertainty=_summary(propagated@propagated.T),
                adjusted_coolant_J=(energy@gains).tolist(),
                **_drift(knots,cuts,rates@gains-outlet))
