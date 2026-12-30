"""Joint pressure and thermal uncertainty for a translating linear shutter."""
import numpy as np

from .stop_guide import _number
from .stop_motion import _table


def _integrals(edges, beta, shutter, delay):
    """Integrals of gain, gain times path fraction and squared gain."""
    left,right = edges[:-1],edges[1:]
    out = np.zeros((3,len(beta)))
    for (t,a),(u,b) in zip(shutter,shutter[1:]):
        start = np.maximum(left,t+delay)
        length = np.maximum(0.,np.minimum(right,u+delay)-start)
        # Cubic integrand at worst. Zero-length intersections contribute zero.
        for x in (.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)):
            q = start+x*length
            gain = a+(b-a)*np.clip((q-t-delay)/(u-t),0.,1.)
            r = np.clip((q-left)/(right-left),0.,1.)
            out[0] += .5*length*gain
            out[1] += .5*length*gain*r*(1+beta*(r-1))
            out[2] += .5*length*gain**2
    return out


def _controls(edges,beta,shutter,delay,subdivisions):
    """Delay chords are cut at every possible knot/panel alignment."""
    lo,hi = delay
    if lo==hi:
        yield _integrals(edges,beta,shutter,lo)[None]
        return
    grid = np.linspace(0.,1.,5)
    basis = np.column_stack([c*grid**i*(1-grid)**(4-i) for i,c in enumerate((1,4,6,4,1))])
    inverse = np.linalg.inv(basis)
    events = edges[:,None]-shutter[:,0]
    cuts = np.unique(np.r_[np.linspace(lo,hi,subdivisions+1),events[(events>lo)&(events<hi)]])
    for a,b in zip(cuts,cuts[1:]):
        values = [_integrals(edges,beta,shutter,a+x*(b-a)) for x in grid]
        yield np.einsum("ij,jkl->ikl",inverse,values)


def _knots(W,K,springs,d,moments):
    if springs is None:
        return moments
    n = d.shape[-1]
    arms = W*((np.arange(n)+.5)/n-.5)
    q = K*np.maximum(0.,d)
    pixel = W**2*np.stack([np.mean(q*v,axis=(-2,-1)) for v in (1.,arms[:,None],arms)],axis=-1)
    return np.concatenate([k/K*moments+.5*(1-k/K)*pixel for k in springs])


def _expose(spec,t,panels,beta,W,knots,square,thermal):
    keys = {"shutter","delay_s","subdivisions","force_error_N","moment_error_N_m"}
    if not isinstance(spec,dict) or set(spec)-keys or "shutter" not in spec:
        raise ValueError("expected shutter and optional delay, subdivisions, force and moment errors")
    shutter = np.asarray(spec["shutter"])
    if shutter.ndim!=2 or len(shutter)<2 or shutter.shape[1]!=2:
        raise ValueError("shutter needs [time_s, gain] rows")
    shutter = _table(shutter,shutter.shape,"shutter")
    delay = _table(spec.get("delay_s",[0,0]),(2,),"delay_s")
    if (not np.all(np.diff(shutter[:,0])>0) or np.any(shutter[:,1]<0)
            or not np.any(shutter[:,1]>0) or delay[0]>delay[1]
            or shutter[0,0]+delay[0]<t[0] or shutter[-1,0]+delay[1]>t[-1]):
        raise ValueError("need increasing times, nonnegative nonzero gain, delays fitting the path")
    sub = spec.get("subdivisions",1)
    force = spec.get("force_error_N",0.)
    if type(sub) is not int or sub<1 or not _number(force) or force<0:
        raise ValueError("positive integer subdivisions and nonnegative force error required")
    errors = _table(spec.get("moment_error_N_m",[0,0]),(2,),"moment_error_N_m",True)
    duration = np.diff(shutter[:,0]) @ ((shutter[:-1,1]+shutter[1:,1])/2)
    edges = np.r_[np.linspace(t[:-1],t[1:],panels,endpoint=False).T.ravel(),t[-1]]
    dt = np.diff(edges)
    low,high = [],[]
    arm = W/np.sqrt(12)
    for coeff in _controls(edges,beta,shutter,delay,sub):
        gain,weighted,dose = coeff.transpose(1,0,2)
        centers = gain @ knots[:,:-1]+weighted @ np.diff(knots,axis=1)
        # For each fixed delay, apply Cauchy-Schwarz over each contact
        # panel and over each complete thermal step respectively.
        upper = np.maximum(0.,dose.max(axis=0))
        radius = W*np.sqrt(dt*square*upper).sum()
        radius += thermal @ np.sqrt(upper.reshape(-1,panels).sum(axis=1)/np.diff(t))
        delta = radius*np.array([1.,arm,arm])+duration*np.r_[force,errors]
        low.append(centers.reshape(-1,3)-delta)
        high.append(centers.reshape(-1,3)+delta)
    lower,upper = np.vstack(low),np.vstack(high)
    lower[:,0] = np.maximum(lower[:,0],-duration*force)
    offset = None
    if lower[:,0].min()>0:
        pairs = np.stack([lower,upper],axis=2)
        ratios = pairs[:,1:,:,None]/pairs[:,:1,None,:]
        offset = np.stack([op(ratios,axis=(0,2,3)) for op in (np.min,np.max)],axis=1).tolist()
    return dict(weight_s=float(duration),impulse_N_s=[float(lower[:,0].min()),float(upper[:,0].max())],
                centered_moment_N_m_s=np.column_stack([lower[:,1:].min(axis=0),upper[:,1:].max(axis=0)]).tolist(),
                offset_m=offset)


def exposures(specs,t,panels,beta,W,K,springs,d,moments,square,thermal):
    if not isinstance(specs,dict) or not specs or not all(isinstance(s,str) and s for s in specs):
        raise ValueError("exposures needs named observations")
    knots = _knots(W,K,springs,d,moments)
    return {name:_expose(spec,t,panels,beta,W,knots,square,thermal)
            for name,spec in specs.items()}
