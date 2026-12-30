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


def _integrate(t,values,acceleration,pieces,delay,window):
    """Signed mean and per-channel absolute interpolation allowance at one delay."""
    dt = np.diff(t)
    out = np.zeros((2,values.shape[1]))
    changes = np.diff(values,axis=0)
    for a,b,left,right in pieces:
        start = np.maximum(t[:-1],max(a+delay,window[0]))
        span = np.maximum(0.,np.minimum(t[1:],min(b+delay,window[1]))-start)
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


def _controls(spec,schedule=None):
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
    difference = "reference" in spec and (schedule is None or len(schedule)==1)
    if "residual_grid" in spec:
        amp = _table(spec.get("amplitude"),(len(t),),"amplitude")
        bound = _table(spec.get("amplitude_acceleration_s2",np.zeros(len(t)-1)),
                       (len(t)-1,),"amplitude_acceleration_s2",True)
        # Both shutters integrate to unity. Remove a constant exactly.
        if difference and np.all(amp==amp[0]):
            amp.fill(0.)
        values = np.column_stack([values,amp])
        acc = np.column_stack([acc,bound])
    elif "amplitude" in spec or "amplitude_acceleration_s2" in spec:
        raise ValueError("amplitude requires residual_grid")
    delay = _table(spec.get("delay_s",[0.,0.]),(2,),"delay_s")
    sub = spec.get("subdivisions",1)
    if type(sub) is not int or sub<1 or delay[0]>delay[1] or np.any(np.diff(t)<=0):
        raise ValueError("need increasing times, ordered delay and positive integer subdivisions")
    groups = [_pattern(group["traces"],difference) for group in spec.get("patterns",[])]
    first = max([t[0]]+[group[3] for group in groups])
    last = min([t[-1]]+[group[4] for group in groups])
    pieces = list(_pieces(spec,[first,last],delay))

    def clip(d,window):
        out = _integrate(t,values,acc,pieces,d,window)
        if not groups:
            return out
        amplitudes = np.zeros((2,len(groups)))
        for i,(knots,total,errors,_,_) in enumerate(groups):
            amplitudes[0,i] = _integrate(knots,total[:,None],np.zeros((len(knots)-1,1)),pieces,d,window)[0,0]
            for times,bounds in errors:
                amplitudes[1,i] += _integrate(times,np.zeros((len(times),1)),bounds[:,None],pieces,d,window)[1,0]
        return np.column_stack([out,amplitudes])

    def evaluate(d):
        if schedule is None:
            return clip(d,(first,last))
        # Clip the quadrature, never the original interpolation intervals.
        # A return to the same state reuses its reciprocal solution.
        return np.stack([sum(clip(d,w) for w in windows) for windows in schedule])

    lo,hi = delay
    if not pieces or lo==hi:
        yield evaluate(lo)[None]
        return
    # Each overlap has affine limits until an endpoint crosses a knot.
    # Linear gain times quadratic temperature allowance yields degree <=4 in delay.
    knots = np.unique(np.concatenate([t]+[group[0] for group in groups]))
    if schedule is not None:
        knots = np.unique(np.r_[knots,np.vstack(schedule).ravel()])
    events = knots[:,None]-np.asarray(pieces)[:,:2].ravel()
    cuts = np.unique(np.r_[np.linspace(lo,hi,sub+1),events[(lo<events)&(events<hi)]])
    x = np.linspace(0.,1.,5)
    basis = np.column_stack([c*x**i*(1-x)**(4-i) for i,c in enumerate((1,4,6,4,1))])
    for a,b in zip(cuts,cuts[1:]):
        samples = [evaluate(a+z*(b-a)) for z in x]
        yield np.linalg.solve(basis,np.reshape(samples,(5,-1))).reshape(5,*samples[0].shape)


def _response(rhs,trial,residual,budgets,intervals,spatial,n,scheduled):
    """Enclose response for every common delay using the same elastic operator."""
    slope = (rhs[:,-1] @ trial[:,:2]+trial[:,-1] @ (rhs[:,:2]-trial[:,:2])
             +.5*residual[:,-1] @ residual[:,:2])
    # Compress the two thermal residuals without squaring their condition number.
    factor = .5*np.linalg.norm(residual[:,-1])*np.linalg.qr(residual[:,:2],mode="r")
    shifts = np.array([g["increment_rad"] for g in budgets])
    errors = np.array([g["error_rad"] for g in budgets])
    # For known amplitude controls we can combine the nominal sensor
    # weights before propagating the shared node errors across states.
    other = np.array([g["remainder_rad"]+g.get("curvature",{}).get("center_error_rad",0.)
                      for g in budgets])
    signs = np.array(list(product((-1.,1.),repeat=2)))

    def bounds_for_block(block,fixed):
        # For every fixed spring field and 3-D pattern the exact response
        # is linear in all channels. Bound each joint vertex separately.
        endpoints = block[:,0,None,:]+block[:,1,None,:]*np.array([-1.,1.])[:,None]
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
            radius = np.where(fixed,other,errors)[:,None,:] if scheduled else errors
            error = abs(endpoints[:,:,2:])*radius
            left = left.reshape(-1,4)+(shift-error).min(axis=1).sum(axis=1)[:,None]
            right = right.reshape(-1,4)+(shift+error).max(axis=1).sum(axis=1)[:,None]
        return np.column_stack([left.reshape(-1,4).min(axis=1),
                                right.reshape(-1,4).max(axis=1)])
    return bounds_for_block


def _schedule(data,times):
    if not isinstance(data,dict) or set(data)!={"states","switch_s","sequence"}:
        raise ValueError("support_schedule needs states, switch_s and sequence")
    states,seq = data["states"],data["sequence"]
    if (not isinstance(states,list) or not states or not isinstance(seq,list) or not seq
            or any(type(i) is not int for i in seq) or set(seq)!=set(range(len(states)))):
        raise ValueError("sequence must use every zero-based state index")
    cuts = _table(data["switch_s"],(len(seq)-1,),"switch_s")
    t = np.asarray(times)
    if t.ndim!=1 or len(t)<2:
        raise ValueError("need two or more times_s")
    t = _table(t,t.shape,"times_s")
    edges = np.r_[t[0],cuts,t[-1]]
    if np.any(np.diff(edges)<=0):
        raise ValueError("support switches must increase inside the history")
    windows = [[] for _ in states]
    for i,a,b in zip(seq,edges,edges[1:]):
        windows[i].append((a,b))
    return windows


def _report(low,high,budgets,multiple):
    ranges = np.column_stack([low,high]).tolist()
    result = dict(delta_K=ranges[:2])
    if multiple:
        result["patterns"] = [dict(amplitude=a,residual_grid=g) for a,g in zip(ranges[2:],budgets)]
    elif budgets:
        result.update(amplitude=ranges[2],residual_grid=budgets[0])
    return result


def _shared_nodes(patterns,budgets):
    # A single node offset contributes once with the signed sum of the
    # sensitivity rows. Keep curvature and omitted fields separate.
    data = []
    for j,g in enumerate(patterns):
        if "node_error_K" not in g and "common_error_K" not in g:
            continue
        rows = [state[j] for state in budgets]
        w = np.stack([np.ravel(row["sensitivity_rad_K"]) for row in rows])
        noise = np.ravel(g.get("node_error_K",0.))
        bias = g.get("common_error_K",0.)
        separate = np.array([row["node_error_rad"]+row["common_error_rad"] for row in rows])
        data.append((j+2,w,noise,bias,separate))

    def radii(block,fixed):
        shared = np.zeros(len(block))
        independent = np.zeros(len(block))
        for j,w,noise,bias,separate in data:
            amplitude = block[:,:,0,j]
            combined = amplitude @ w
            common = (abs(combined)*noise).sum(axis=1)+bias*abs(combined.sum(axis=1))
            shared += np.where(fixed[:,j-2],common,0.)
            independent += np.where(fixed[:,j-2],abs(amplitude) @ separate,0.)
        return shared[:,None],independent[:,None]
    return radii


def expose(spec,systems,patterns,n,schedule):
    """Enclose the joint controls before taking a hull over clock delay."""
    spec = dict(spec)
    spec.pop("support_schedule",None)
    responses = [_response(*fields,grid,intervals,spatial,n,schedule is not None)
                 for fields,grid,intervals,spatial in systems]
    budgets = [s[1] for s in systems]
    radii = _shared_nodes(patterns,budgets) if schedule is not None else None
    low = np.full((len(systems),2+len(patterns)),np.inf)
    high = -low
    limits = np.array([np.inf,-np.inf])
    separate = limits.copy()
    for block in _controls(spec,schedule):
        if schedule is None:
            block = block[:,None]
        low = np.minimum(low,(block[:,:,0]-abs(block[:,:,1])).min(axis=0))
        high = np.maximum(high,(block[:,:,0]+abs(block[:,:,1])).max(axis=0))
        # With uncertain amplitudes the best endpoint may depend on
        # the node errors. Leave those controls fully separated.
        fixed = np.all(block[:,:,1,2:]==0.,axis=1)
        rows = sum(fn(block[:,i],fixed) for i,fn in enumerate(responses))
        if radii is not None:
            shared,independent = radii(block,fixed)
            apart = rows+independent*[-1.,1.]
            separate[0] = min(separate[0],apart[:,0].min())
            separate[1] = max(separate[1],apart[:,1].max())
            rows += shared*[-1.,1.]
        limits[0] = min(limits[0],rows[:,0].min())
        limits[1] = max(limits[1],rows[:,1].max())
    reports = [_report(a,b,g,"patterns" in spec) for a,b,g in zip(low,high,budgets)]
    extra = (reports[0] if schedule is None else
             dict(states=reports,separate_node_bow_rad=separate.tolist()))
    return dict(**extra,difference="reference" in spec,bow_rad=limits.tolist())
