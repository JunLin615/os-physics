"""Projection events for a rotating source and moving receivers."""
from itertools import combinations
from math import acos, atan2, cos, fsum, hypot, pi, sin

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.optimize import brentq
from scipy.spatial.transform import Rotation


def _value(row, angle, t):
    if angle is None:
        return float(cheb.chebval(2*t-1,row))
    a,b,c,d = row
    return fsum((a,b*t,-2*c*sin(.5*angle*t)**2,d*sin(angle*t)))


def mean(row, angle, lo, hi):
    """Average the harmonic terms over a fractional knot interval."""
    if angle is None:
        # Gauss integration is exact for the fitted polynomial. Avoid
        # differencing antiderivatives at nearly coincident cuts.
        x,w = np.polynomial.legendre.leggauss((len(row)+1)//2)
        return float(.5*(w @ cheb.chebval((lo+hi-1)+(hi-lo)*x,row)))
    _,_,c,d = row
    mid = .5*(lo+hi)
    half = .5*angle*(hi-lo)
    # Avoid cancellation for arcs spanning very small angles.
    correction = (half**2*(-1/6+half**2/120) if abs(half)<1e-3
                  else sin(half)/half-1)
    return fsum((_value(row,angle,mid),correction*c*cos(angle*mid),
                 correction*d*sin(angle*mid)))


def _roots(row, angle):
    if angle is None:
        for z in cheb.chebroots(row):
            if z.imag==0 and -1<=z.real<=1:
                yield float((1+z.real)/2)
        return
    # b + angle*(d*cos - c*sin) vanishes at the monotonicity breaks.
    _,b,c,d = row
    size = angle*hypot(c,d)
    breaks = {0.,1.}
    if size and abs(b)<=size:
        phase = atan2(c,d)
        limit = acos(-b/size)
        for sign in (-1,1):
            t = ((sign*limit-phase)%(2*pi))/angle
            if 0<t<1:
                breaks.add(t)
    def f(t):
        return _value(row,angle,t)
    ticks = sorted(breaks)
    for a,b in zip(ticks,ticks[1:]):
        u,v = f(a),f(b)
        if not u:
            yield a
        if u<0<v or u>0>v:
            yield brentq(f,a,b,xtol=1e-16)


def _curve(x, axis):
    # Coefficients for 1, t, cos(angle*t)-1, sin(angle*t).
    return np.stack((x,np.zeros(3),x-axis*(axis@x),np.cross(axis,x)))


def history(point, normal, node, receivers, ids, a, b, before, after, left, right, area, laws, order=None):
    if order is not None:
        from ._partition_turn import curves
        fitted = curves(order,point,normal,node,receivers,ids,a,b,before,after,laws)
        return _events(fitted,None,left,right,area,laws)
    vector = Rotation.from_matrix(after[node] @ before[node].T).as_rotvec()
    angle = float(np.linalg.norm(vector))
    if angle>=pi-1e-12:
        raise ValueError("split ambiguous half-turn at an intermediate rotation")
    axis = vector/angle if angle else np.zeros(3)
    source = _curve(before[node] @ point,axis)
    facing = _curve(before[node] @ normal,axis)
    curves = {}
    # Upper bounds on the basis magnitudes for a broad phase rejection.
    extent = np.array([1.,2*sin(.5*angle)**2,min(1.,angle)])
    unit = np.array([1.,0.,0.,0.])
    for name,law in laws.items():
        skin = receivers[name]
        reach = unit*law["search_m"]
        for j,n in enumerate(skin["n"]):
            target = ids[skin["rows"][j,0]]
            if not np.array_equal(before[target],after[target]):
                raise ValueError("projection_windows requires constant receiver orientation")
            delta = source.copy()
            delta[0] += a[node]-a[target]-skin["tri"][j,0]
            delta[1] = (b[node]-a[node])-(b[target]-a[target])
            gap = delta @ n
            u,v = (delta @ skin["dual"][j]).T
            edge = skin["tri"][j]-skin["tri"][j,0]
            checks = np.vstack((-facing @ n,unit*(1+1e-12)-u-v,u+unit*1e-12,v+unit*1e-12,
                                reach-gap,reach+gap,delta.T+reach-np.outer(edge.min(0),unit),
                                np.outer(edge.max(0),unit)+reach-delta.T))
            if np.any(checks[:,0]+abs(checks[:,1:]) @ extent<0):
                continue
            key = name,j
            curves[key] = gap,checks
    return _events(curves,angle,left,right,area,laws)


def _events(curves,angle,left,right,area,laws):
    cuts = {0.,1.}
    zeros = {}
    ties = {}
    for key,(gap,checks) in curves.items():
        # Preserve the defining equality at the approximate root.
        # A tiny signed residual must not flip a resolved event.
        for index,row in enumerate((gap,*checks)):
            for t in _roots(row,angle):
                cuts.add(t)
                zeros.setdefault((key,t),[]).append(index-1)
    for (p,(g,_)),(q,(h,_)) in combinations(curves.items(),2):
        for t in _roots(g-h,angle):
            cuts.add(t)
            ties.setdefault(t,[]).append((p,q))

    def valid(t):
        if angle is not None:
            basis = np.array([1.,t,-2*sin(.5*angle*t)**2,sin(angle*t)])
        result = set()
        for key,(_,checks) in curves.items():
            margins = (checks @ basis if angle is not None else
                       cheb.chebval(2*t-1,checks.T))
            for i in zeros.get((key,t),()):
                if i>=0:
                    margins[i] = 0.
            if margins[0]>0 and (margins[1:]>=0).all():
                result.add(key)
        return result

    def depth(key,t):
        return 0. if -1 in zeros.get((key,t),()) else _value(curves[key][0],angle,t)

    def winner(t,keys):
        values = {k:depth(k,t) for k in keys}
        for p,q in ties.get(t,()):
            if p in keys and q in keys:
                values[p] = values[q] = min(values[p],values[q])
        return min(keys,key=lambda k:(values[k],k),default=None)

    def state(t,key):
        if key is None:
            return dict(partner=None,gap_m=None,state="unprojected")
        g = depth(key,t)
        return dict(partner=list(key),gap_m=g,state="pressed" if g<0 else "open" if g>0 else "touching")

    # Discard roots of inactive inequalities so distant faces do not
    # introduce artificial thermal substeps.
    ticks = sorted(cuts)
    active = [valid((u+v)/2) for u,v in zip(ticks,ticks[1:])]
    keep = [0.]
    for i,t in enumerate(ticks[1:-1]):
        l,r = (ticks[i]+t)/2,(ticks[i+2]+t)/2
        p,q = winner(l,active[i]),winner(r,active[i+1])
        now = valid(t)
        if (p!=q or active[i]!=active[i+1] or now!=active[i] or winner(t,now)!=p
                or state(l,p)["state"]!=state(r,q)["state"] or -1 in zeros.get((p,t),())):
            keep.append(t)
    keep.append(1.)
    times = [left+(right-left)*t if t!=1 else right for t in keep]
    spans,events = [],[]
    keys = []
    for i,(u,v) in enumerate(zip(keep,keep[1:])):
        mid = (u+v)/2
        key = winner(mid,valid(mid))
        keys.append(key)
        sample = state(mid,key)
        dt = (v-u)*(right-left)
        span = dict(interval_s=times[i:i+2],duration_s=dt,partner=sample["partner"],
                    state=sample["state"],unresolved=times[i]==times[i+1] or mid in (u,v),
                    gap_m=[state(t,key)["gap_m"] for t in (u,v)],normal_impulse_Ns=0.)
        if key is not None:
            row = curves[key][0]
            span["arc"] = dict(coefficients_m=row.tolist(),angle_rad=angle,fraction=[u,v])
            if angle is None:
                span["arc"]["basis"] = "chebyshev_2t_minus_1"
            span["mean_gap_m"] = mean(row,angle,u,v)
            span["normal_impulse_Ns"] = area*dt*laws[key[0]]["kn_Pa_m"]*max(0.,-span["mean_gap_m"])
        spans.append(span)
    for i,t in enumerate(keep):
        now = valid(t)
        at = state(t,winner(t,now))
        prior = state(t,keys[i-1]) if i else None
        next_state = state(t,keys[i]) if i<len(keys) else None
        adjacent = set()
        if prior:
            adjacent.update(valid((keep[i-1]+t)/2))
        if next_state:
            adjacent.update(valid((keep[i+1]+t)/2))
        grazing = bool(prior and next_state and at["state"]=="touching"
                       and spans[i-1]["state"]==spans[i]["state"]=="open")
        events.append(dict(time_s=times[i],before=prior,at=at,after=next_state,
                           isolated_candidates=[list(k) for k in sorted(now-adjacent)],grazing=grazing))
    return spans,events
