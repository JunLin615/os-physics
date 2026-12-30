"""Propagate shared affine timing modes and independent knot jitter."""

import math

import numpy as np


def timing(case,t):
    if not isinstance(case,dict) or case.keys()!={"jitter_s","modes_s"}:
        raise ValueError("clock_uncertainty requires jitter_s and modes_s")
    jitter = case["jitter_s"]
    modes = case["modes_s"]
    if (type(jitter) not in (int,float) or not 0<=jitter<math.inf
            or not isinstance(modes,list)
            or any(not isinstance(row,list) or len(row)!=len(t)
                   or any(type(v) not in (int,float) or not math.isfinite(v) for v in row)
                   for row in modes)):
        raise ValueError("give nonnegative jitter and finite mode rows matching the times")
    shapes = np.array(modes,float).reshape(-1,len(t))
    # Uniform timing shifts have no effect on elapsed ages.
    shapes -= shapes[:,:1]
    gap = 2*jitter+np.sum(abs(np.diff(shapes,axis=1)),axis=0)
    rate = np.max(gap/np.diff(t))
    span = 2*jitter+np.sum(np.ptp(shapes,axis=1))
    if not rate<1 or not math.isfinite(span):
        raise ValueError("all admissible clocks must preserve strict knot order")
    return jitter,shapes,gap,float(rate),float(span)


def derivatives(t,slope,contrasts,kernel):
    """Adjoint for moving both endpoints of each ramp and the observation."""
    out = np.zeros_like(contrasts,dtype=float)
    for i in np.flatnonzero(np.any(contrasts!=0,axis=0)):
        if not i:
            continue
        age = t[i]-t[:i+1]
        m,p = kernel(age)
        dm = -np.diff(m)
        right = (age[:-1]*dm+np.diff(p))/np.diff(t[:i+1])
        column = contrasts[:,i,None]*slope[:i]
        out[:,:i] -= column*(dm-right)
        out[:,1:i+1] -= column*right
        out[:,i] += column@dm
    return out


def budget(t,y,weights,uncertainty,quantum,data):
    jitter,shapes,gaps,_,_ = timing(uncertainty,t)
    rate = np.r_[0.,np.maximum.accumulate(gaps/np.diff(t))]
    span = 2*jitter+np.sum(np.maximum.accumulate(shapes,axis=1)
                          -np.minimum.accumulate(shapes,axis=1),axis=0)
    span[0] = 0.
    price = np.array(data["time_sensitivities_K_s"])
    gradient = np.column_stack((jitter*price,price@shapes.T))
    slopes = abs(np.diff(y))/np.diff(t)
    # Convolution against translated slope. Changing variables between
    # nominal and moved ages loses at most 1/(1-theta*rate).
    def running(values):
        return np.r_[0.,np.maximum.accumulate(values)]
    area = np.minimum(1.,.5/(1-rate))
    rounding = quantum/np.diff(t)
    variation = 2*data["variation_half_s"]
    gain = data["input_gain_bound"]
    error = variation*area*span**2*running(slopes+rounding)
    tail = np.array(data["image_fraction"])*span*running(slopes)
    w = np.array(weights,float)
    mixed = abs(w)@(gain*span*running(rounding))
    # For the target displacement integrate the rounding slope by parts.
    # For the input displacement retain the signed translates together.
    for i,c in enumerate(w):
        used = np.flatnonzero(c)
        if not len(used) or not quantum:
            continue
        last = used[-1]
        total = sum(abs(c))
        combined = min(gain*total,gain*abs(sum(c))
                       +variation*(abs(np.cumsum(c)[:-1])@np.diff(t)))
        support = span[last]/2
        moved = support*(total*variation*quantum+combined*running(rounding)[last])
        mixed[i] = min(mixed[i],moved)
    residual = abs(w)@(tail+error)+mixed
    return gradient,residual
