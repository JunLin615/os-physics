"""Signed heat outcomes for specified probe and fluid scenarios."""
import numpy as np


def parse(shifts, feeds):
    keys = {"common_K","inlet_K","outlet_K"}
    if not isinstance(shifts,dict) or not shifts.keys() <= keys|{"feeds_K"}:
        raise ValueError("check probe_shifts channels")
    labelled = shifts.get("feeds_K",{})
    if not isinstance(labelled,dict) or not labelled.keys() <= (feeds or {}).keys():
        raise ValueError("match feeds_K to named inlet probes")

    def endpoints(value):
        pair = [value,value] if type(value) in (int,float) else value
        if (not isinstance(pair,list) or len(pair)!=2
                or any(type(x) not in (int,float) or not np.isfinite(x) for x in pair)):
            raise ValueError("probe shifts require finite K or start and end K")
        return np.asarray(pair,float)

    return dict(feeds_K={k:endpoints(v) for k,v in labelled.items()},
                **{k:endpoints(shifts.get(k,0)) for k in keys})


def direction(energy,p,band,variances=None):
    """Last column is the whole window, preserving shared errors across time."""
    y = np.asarray(energy)
    y = np.column_stack([y,y.sum(axis=1)])
    result = dict(deadband_J=band)
    if variances is None:
        result.update(positive_probability=(p@(y>band)).tolist(),
                      negative_probability=(p@(y< -band)).tolist(),
                      unresolved_probability=(p@(np.abs(y)<=band)).tolist())
    else:
        # Conditional one-sided Cantelli bounds need only the gain covariance.
        var = np.maximum(0,np.asarray(variances))
        for sign,key in [(1,"positive"),(-1,"negative")]:
            d2 = np.maximum(sign*y-band,0)**2
            bound = np.divide(d2,d2+var,out=np.zeros_like(d2),where=d2>0)
            result[key+"_probability_lower_bound"] = (p@bound).tolist()
    return result
