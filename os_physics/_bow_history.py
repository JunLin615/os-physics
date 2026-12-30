"""Quasistatic, thermal bow under a shared shutter delay."""
from itertools import product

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


def _controls(spec):
    keys = {"times_s","delta_K","shutter","reference","delay_s","subdivisions","acceleration_K_s2"}
    keys.update(("supports","residual_grid","amplitude","amplitude_acceleration_s2"))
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
        values = np.column_stack([values,amp-amp[0] if "reference" in spec else amp])
        acc = np.column_stack([acc,bound])
    elif "amplitude" in spec or "amplitude_acceleration_s2" in spec:
        raise ValueError("amplitude requires residual_grid")
    delay = _table(spec.get("delay_s",[0.,0.]),(2,),"delay_s")
    sub = spec.get("subdivisions",1)
    if type(sub) is not int or sub<1 or delay[0]>delay[1] or np.any(np.diff(t)<=0):
        raise ValueError("need increasing times, ordered delay and positive integer subdivisions")
    pieces = list(_pieces(spec,t,delay))
    lo,hi = delay
    if not pieces or lo==hi:
        yield _integrate(t,values,acc,pieces,lo)[None]
        return
    # Each overlap has affine limits until an endpoint crosses a knot.
    # Linear gain times quadratic temperature allowance yields degree <=4 in delay.
    events = t[:,None]-np.asarray(pieces)[:,:2].ravel()
    cuts = np.unique(np.r_[np.linspace(lo,hi,sub+1),events[(lo<events)&(events<hi)]])
    x = np.linspace(0.,1.,5)
    basis = np.column_stack([c*x**i*(1-x)**(4-i) for i,c in enumerate((1,4,6,4,1))])
    for a,b in zip(cuts,cuts[1:]):
        samples = [_integrate(t,values,acc,pieces,a+z*(b-a)) for z in x]
        yield np.linalg.solve(basis,np.reshape(samples,(5,-1))).reshape(5,2,-1)


def expose(spec,rhs,trial,residual,grid,intervals,spatial,n):
    """Enclose response for every common delay using the same elastic operator."""
    slope = (rhs[:,-1] @ trial[:,:2]+trial[:,-1] @ (rhs[:,:2]-trial[:,:2])
             +.5*residual[:,-1] @ residual[:,:2])
    # Compress the two thermal residuals without squaring their condition number.
    factor = .5*np.linalg.norm(residual[:,-1])*np.linalg.qr(residual[:,:2],mode="r")
    channels = 2 if grid is None else 3
    signs = np.array(list(product((-1.,1.),repeat=channels)))
    low,high = np.full(channels,np.inf),np.full(channels,-np.inf)
    lower,upper = np.inf,-np.inf
    for block in _controls(spec):
        # For every fixed spring field and 3-D pattern the exact response
        # is linear in all channels. Bound each joint vertex separately.
        corners = (block[:,0,None,:]+block[:,1,None,:]*signs).reshape(-1,channels)
        low = np.minimum(low,corners.min(axis=0))
        high = np.maximum(high,corners.max(axis=0))
        if intervals:
            from .guide_bow import _envelope
            def bounds(pair):
                fields = (np.column_stack([v[:,:2] @ pair,v[:,-1]])
                          for v in (rhs,trial,residual))
                return _envelope(*fields,n,intervals,spatial)
            pairs,indices = np.unique(corners[:,:2],axis=0,return_inverse=True)
            limits = np.array([bounds(pair) for pair in pairs])
            left,right = limits[indices.ravel()].T
        else:
            center = corners[:,:2] @ slope
            radius = np.linalg.norm(corners[:,:2] @ factor.T,axis=1)
            left,right = center-radius,center+radius
        if grid is not None:
            shift = corners[:,2]*grid["increment_rad"]
            error = abs(corners[:,2])*grid["error_rad"]
            left,right = left+shift-error,right+shift+error
        lower = min(lower,left.min())
        upper = max(upper,right.max())
    ranges = np.column_stack([low,high]).tolist()
    extra = {} if grid is None else dict(amplitude=ranges[2],residual_grid=grid)
    return dict(**extra,difference="reference" in spec,delta_K=ranges[:2],
                bow_rad=[float(lower),float(upper)])
