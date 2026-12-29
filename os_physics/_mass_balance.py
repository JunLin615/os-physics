"""Compare independently metered discharge with the sum of supply meters."""
import numpy as np


def check(edges, feeds, report, *, outlet_rate, fit=None):
    from .calorimetry import _channel, _coverage

    t,y = _channel("rate",outlet_rate,True)
    gap = _coverage(edges,"outlet_rate",outlet_rate,t)
    streams = [_channel("rate",feed["rate"],True) for feed in feeds.values()]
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
    if fit is not None:
        result["fit"] = _fit(reference,masses,rates,outlet,knots,cuts,report,**fit)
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


def _fit(reference,masses,rates,outlet,knots,cuts,report,*,source,sigma_kg,
         holdout=(),rank_rtol=1e-10):
    if not isinstance(source,str) or not source.strip():
        raise ValueError("provide a source for the gain fit")
    sigma = np.asarray(sigma_kg,float)
    if (sigma.shape not in [(),reference.shape] or np.any(sigma<=0) or not np.isfinite(sigma).all()
            or type(rank_rtol) not in (int,float) or not 0<rank_rtol<1):
        raise ValueError("provide positive interval mass sigma_kg and relative rank threshold")
    sigma = np.broadcast_to(sigma,reference.shape)
    train = np.ones(len(reference),bool)
    for i in holdout:
        if type(i) is not int or not 0<=i<len(train) or not train[i]:
            raise ValueError("holdout indices must be valid and unique")
        train[i] = False
    design = masses[train]/sigma[train,None]
    target = reference[train]/sigma[train]
    u,s,v = np.linalg.svd(design,full_matrices=False)
    rank = int(np.sum(s>rank_rtol*s[0])) if len(s) else 0
    summary = dict(source=source,rank=rank,singular_values=s.tolist(),holdout=list(holdout))
    if rank<masses.shape[1]:
        return dict(summary,status="rank_deficient")
    factor = v.T/s
    gains = factor@(u.T@target)
    if np.any(gains<=0):
        return dict(summary,status="nonpositive_gain")
    energy = np.column_stack([r["coolant_J"] for r in report["feeds"].values()])
    residual = masses@gains-reference
    from ._calorimeter_covariance import _summary
    propagated = energy@factor
    return dict(summary,status="fitted",gains=gains.tolist(),gain_covariance=(factor@factor.T).tolist(),
                chi_square=float(np.sum((residual[train]/sigma[train])**2)),
                holdout_rmse_kg=float(np.sqrt(np.mean(residual[~train]**2))) if holdout else None,
                gain_uncertainty=_summary(propagated@propagated.T),
                adjusted_coolant_J=(energy@gains).tolist(),
                **_drift(knots,cuts,rates@gains-outlet))
