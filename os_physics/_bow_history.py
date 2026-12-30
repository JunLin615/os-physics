"""Quasistatic, thermal bow under a shared shutter delay."""
from itertools import product
from math import fsum

import numpy as np

from .stop_motion import _table


def _pieces(spec,t,delay):
    """Form normalized shutter difference, split at jumps and zero crossings."""
    windows = []
    for name,sign in (("shutter",1.),("reference",-1.)):
        if name=="reference" and name not in spec:
            continue
        rows = np.asarray(spec.get(name))
        if rows.ndim!=2 or rows.shape[1]!=2 or len(rows)<2:
            raise ValueError(f"{name} needs [time_s,gain] rows")
        x,g = _table(rows,rows.shape,name).T
        dt = np.diff(x)
        mass = dt @ ((g[:-1]+g[1:])/2)
        if (np.any(dt<=0) or np.any(g<0) or mass<=0 or not np.isfinite(mass)
                or x[0]+delay[0]<t[0] or x[-1]+delay[1]>t[-1]):
            raise ValueError("need increasing times, nonnegative gain and nonzero shutters fitting history")
        windows.append((x,sign*g/mass))

    cuts = np.unique(np.concatenate([x for x,_ in windows]))
    for a,b in zip(cuts,cuts[1:]):
        left,right = np.zeros(2)
        for x,g in windows:
            if x[0]<=a and b<=x[-1]:
                dl,dr = np.interp([a,b],x,g)
                left += dl
                right += dr
        if left<0<right or right<0<left:
            c = a+(b-a)*left/(left-right)
            if not a<c<b:
                raise ValueError("shutter crossing unresolved at floating point precision")
            yield a,c,left,0.
            yield c,b,0.,right
        elif left or right:
            yield a,b,left,right


def _integrate(t,values,acceleration,pieces,delay):
    """Signed mean and per-channel absolute interpolation allowance at one delay."""
    dt = np.diff(t)
    out = np.zeros((2,values.shape[1]))
    changes = np.diff(values,axis=0)
    for a,b,left,right in pieces:
        start = np.maximum(t[:-1],a+delay)
        span = np.maximum(0.,np.minimum(t[1:],b+delay)-start)
        for x in (.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)):
            q = start+span*x
            gain = left+(right-left)*np.clip((q-delay-a)/(b-a),0.,1.)
            weight = gain*span/2
            r = np.clip((q-t[:-1])/dt,0.,1.)
            out[0] += weight @ values[:-1]+(weight*r) @ changes
            out[1] += (abs(weight)*dt**2*r*(1-r)/2) @ acceleration
    return out


def grids(spec):
    """Each group denotes a single physical pattern including its errors."""
    if "patterns" not in spec:
        return [spec["residual_grid"]] if "residual_grid" in spec else []
    groups = spec["patterns"]
    if ({"residual_grid","amplitude","amplitude_acceleration_s2"} & set(spec)
            or not isinstance(groups,list) or not groups):
        raise ValueError("need nonempty patterns without a separate residual_grid or amplitude")
    for group in groups:
        if (not isinstance(group,dict) or set(group)!={"residual_grid","traces"}
                or not isinstance(group["traces"],list) or not group["traces"]):
            raise ValueError("each pattern needs residual_grid and nonempty traces")
    return [group["residual_grid"] for group in groups]


def _pattern(traces,difference):
    """Sum interpolants on the union grid, preserving original error spans."""
    data = []
    for trace in traces:
        if not isinstance(trace,dict) or set(trace)-{"times_s","amplitude","amplitude_acceleration_s2"}:
            raise ValueError("invalid pattern trace")
        times = np.asarray(trace.get("times_s"))
        if times.ndim!=1 or len(times)<2:
            raise ValueError("each pattern trace needs two or more times_s")
        t = _table(times,times.shape,"times_s")
        if np.any(np.diff(t)<=0):
            raise ValueError("pattern trace times must increase")
        a = _table(trace.get("amplitude"),t.shape,"amplitude")
        bound = _table(trace.get("amplitude_acceleration_s2",np.zeros(len(t)-1)),
                       (len(t)-1,),"amplitude_acceleration_s2",True)
        data.append((t,a,bound))
    knots = np.unique(np.concatenate([t for t,_,_ in data]))
    values = np.stack([np.interp(knots,t,a) for t,a,_ in data])
    total = np.array([fsum(row) for row in values.T])
    if difference and np.all(total==total[0]):
        total.fill(0.)
    errors = [(t,b) for t,_,b in data if np.any(b)]
    return knots,total,errors,max(t[0] for t,_,_ in data),min(t[-1] for t,_,_ in data)


def _controls(spec):
    keys = {"times_s","delta_K","shutter","reference","delay_s","subdivisions","acceleration_K_s2"}
    keys.update(("supports","residual_grid","amplitude","amplitude_acceleration_s2","patterns"))
    if not isinstance(spec,dict) or set(spec)-keys:
        raise ValueError("invalid history")
    times = np.asarray(spec.get("times_s"))
    if times.ndim!=1 or len(times)<2:
        raise ValueError("need two or more times_s")
    t = _table(times,times.shape,"times_s")
    values = _table(spec.get("delta_K"),(len(t),2),"delta_K")
    shape = (len(t)-1,2)
    acc = _table(spec.get("acceleration_K_s2",np.zeros(shape)),shape,"acceleration_K_s2",True)
    if "residual_grid" in spec:
        amp = _table(spec.get("amplitude"),(len(t),),"amplitude")
        bound = _table(spec.get("amplitude_acceleration_s2",np.zeros(len(t)-1)),
                       (len(t)-1,),"amplitude_acceleration_s2",True)
        # Both shutters integrate to unity. Remove a constant exactly.
        if "reference" in spec and np.all(amp==amp[0]):
            amp.fill(0.)
        values = np.column_stack([values,amp])
        acc = np.column_stack([acc,bound])
    elif "amplitude" in spec or "amplitude_acceleration_s2" in spec:
        raise ValueError("amplitude requires residual_grid")
    delay = _table(spec.get("delay_s",[0.,0.]),(2,),"delay_s")
    sub = spec.get("subdivisions",1)
    if type(sub) is not int or sub<1 or delay[0]>delay[1] or np.any(np.diff(t)<=0):
        raise ValueError("need increasing times, ordered delay and positive integer subdivisions")
    groups = [_pattern(group["traces"],"reference" in spec) for group in spec.get("patterns",[])]
    first = max([t[0]]+[group[3] for group in groups])
    last = min([t[-1]]+[group[4] for group in groups])
    pieces = list(_pieces(spec,[first,last],delay))

    def evaluate(d):
        out = _integrate(t,values,acc,pieces,d)
        if not groups:
            return out
        amplitudes = np.zeros((2,len(groups)))
        for i,(knots,total,errors,_,_) in enumerate(groups):
            amplitudes[0,i] = _integrate(knots,total[:,None],np.zeros((len(knots)-1,1)),pieces,d)[0,0]
            for times,bounds in errors:
                amplitudes[1,i] += _integrate(times,np.zeros((len(times),1)),bounds[:,None],pieces,d)[1,0]
        return np.column_stack([out,amplitudes])

    lo,hi = delay
    if not pieces or lo==hi:
        yield evaluate(lo)[None]
        return
    # Each overlap has affine limits until an endpoint crosses a knot.
    # Linear gain times quadratic temperature allowance yields degree <=4 in delay.
    knots = np.unique(np.concatenate([t]+[group[0] for group in groups]))
    events = knots[:,None]-np.asarray(pieces)[:,:2].ravel()
    cuts = np.unique(np.r_[np.linspace(lo,hi,sub+1),events[(lo<events)&(events<hi)]])
    x = np.linspace(0.,1.,5)
    basis = np.column_stack([c*x**i*(1-x)**(4-i) for i,c in enumerate((1,4,6,4,1))])
    for a,b in zip(cuts,cuts[1:]):
        samples = [evaluate(a+z*(b-a)) for z in x]
        yield np.linalg.solve(basis,np.reshape(samples,(5,-1))).reshape(5,2,-1)


def expose(spec,rhs,trial,residual,budgets,intervals,spatial,n):
    """Enclose response for every common delay using the same elastic operator."""
    slope = (rhs[:,-1] @ trial[:,:2]+trial[:,-1] @ (rhs[:,:2]-trial[:,:2])
             +.5*residual[:,-1] @ residual[:,:2])
    # Compress the two thermal residuals without squaring their condition number.
    factor = .5*np.linalg.norm(residual[:,-1])*np.linalg.qr(residual[:,:2],mode="r")
    channels = 2+len(budgets)
    shifts = np.array([g["increment_rad"] for g in budgets])
    errors = np.array([g["error_rad"] for g in budgets])
    signs = np.array(list(product((-1.,1.),repeat=2)))
    low,high = np.full(channels,np.inf),np.full(channels,-np.inf)
    lower,upper = np.inf,-np.inf
    for block in _controls(spec):
        # For every fixed spring field and 3-D pattern the exact response
        # is linear in all channels. Bound each joint vertex separately.
        endpoints = block[:,0,None,:]+block[:,1,None,:]*np.array([-1.,1.])[:,None]
        low = np.minimum(low,endpoints.min(axis=(0,1)))
        high = np.maximum(high,endpoints.max(axis=(0,1)))
        corners = (block[:,0,None,:2]+block[:,1,None,:2]*signs).reshape(-1,2)
        if intervals:
            from .guide_bow import _envelope
            def bounds(pair):
                fields = (np.column_stack([v[:,:2] @ pair,v[:,-1]])
                          for v in (rhs,trial,residual))
                return _envelope(*fields,n,intervals,spatial)
            pairs,indices = np.unique(corners,axis=0,return_inverse=True)
            limits = np.array([bounds(pair) for pair in pairs])
            left,right = limits[indices.ravel()].T
        else:
            center = corners @ slope
            radius = np.linalg.norm(corners @ factor.T,axis=1)
            left,right = center-radius,center+radius
        if budgets:
            # Each term is additive at a fixed joint control. Choose its
            # endpoint independently without enumerating 2**patterns signs.
            shift = endpoints[:,:,2:]*shifts
            error = abs(endpoints[:,:,2:])*errors
            left = left.reshape(-1,4)+(shift-error).min(axis=1).sum(axis=1)[:,None]
            right = right.reshape(-1,4)+(shift+error).max(axis=1).sum(axis=1)[:,None]
        lower = min(lower,left.min())
        upper = max(upper,right.max())
    ranges = np.column_stack([low,high]).tolist()
    extra = {}
    if "patterns" in spec:
        extra["patterns"] = [dict(amplitude=a,residual_grid=g) for a,g in zip(ranges[2:],budgets)]
    elif budgets:
        extra.update(amplitude=ranges[2],residual_grid=budgets[0])
    return dict(**extra,difference="reference" in spec,delta_K=ranges[:2],
                bow_rad=[float(lower),float(upper)])
