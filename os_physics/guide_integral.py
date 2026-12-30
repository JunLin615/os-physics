"""Independent rational audit of guide_path integration from stored snapshots."""
from fractions import Fraction as Q
from itertools import chain
from math import isqrt

from .elastic_roundoff import _number


def _root(value,bits):
    """Enclose a nonnegative rational square root by two dyadic numbers."""
    q = 1 << bits
    scaled = value*q*q
    n = isqrt(scaled.numerator//scaled.denominator)
    return Q(n,q), Q(n+int(n*n != scaled),q)


def _state(row):
    mean, loads, bulk, variance = row
    d = tuple(tuple(map(_number,line)) for line in mean)
    values = tuple(map(_number,loads))
    r,v = _number(bulk),_number(variance)
    if not d or any(len(line)!=len(d) for line in d):
        raise ValueError("expected a square grid of signed mean penetrations")
    if len(values)!=3 or min(r,v)<0:
        raise ValueError("expected three integrated loads, nonnegative compliance and variance")
    return tuple(chain.from_iterable(d)),values,r,v


def integrate(width_m,stiffness_N_m3,times_s,panels,snapshots,*,time_curvature=None,bits=128):
    """Bracket the two reported endpoints separately for one fixed guide path.

    Per knot supply (pixel mean penetration grid in m, [N,N m,N m],
    compliance residual in J, integrated subpixel variance in m^4).
    Use one stiffness and no additional strain allowance. Float inputs
    retain their represented values. Each returned pair is in Fractions.
    """
    W,K = map(_number,(width_m,stiffness_N_m3))
    times = tuple(map(_number,times_s))
    n = len(times)-1
    if min(W,K)<=0 or n<1 or any(b<=a for a,b in zip(times,times[1:])):
        raise ValueError("positive width and stiffness and increasing times required")
    if any(type(x) is not int or x<1 for x in (panels,bits)):
        raise ValueError("positive integer panels and bits required")
    curve = tuple(map(_number,[0]*n if time_curvature is None else time_curvature))
    if len(curve)!=n or any(abs(x)>1 for x in curve):
        raise ValueError("one curvature in [-1,1] per interval required")
    states = iter(map(_state,snapshots))
    previous = next(states,None)
    center = [Q()]*3
    force,moment = [[Q(),Q()] for _ in range(2)]
    switches = 0
    terms = []
    for i,g in enumerate(curve):
        dt = (times[i+1]-times[i])/panels
        for j in range(panels):
            current = next(states,None)
            if current is None or previous is None or len(previous[0])!=len(current[0]):
                raise ValueError("one same-size snapshot required at every panel endpoint")
            d0,f0,r0,v0 = previous
            d1,f1,r1,v1 = current
            beta = g/(panels+(2*j+1-panels)*g)
            m = Q(1,2)-beta/6
            cross = Q(1,6)-beta*beta/30
            for k,(a,b) in enumerate(zip(f0,f1)):
                center[k] += dt*((1-m)*a+m*b)
            # Positive/negative parts have zero same-knot product.
            # At opposite signs the exact cross sum is |d0*d1|.
            products = [-a*b for a,b in zip(d0,d1) if (a<0<b or b<0<a)]
            switches += len(products)
            change = cross*W**2*sum(products)/len(d0)
            scale2 = (dt*W)**2
            terms.append((scale2*K*((1-m)*r0+m*r1)/4,
                          scale2*K**2*((1-m)*v0+m*v1)/4,scale2*K**2*change))
            square = sum(terms[-1])
            for radius,scale in ((force,1),(moment,W**2/12)):
                low,high = _root(square*scale,bits)
                radius[0] += low
                radius[1] += high
            previous = current
    if next(states,None) is not None:
        raise ValueError("extra snapshot")

    def bounds(c,r):
        return ((c-r[1],c-r[0]),(c+r[0],c+r[1]))

    def quotient(ms):
        # Extremize over the same four endpoint combinations as the solver.
        ratios = []
        for a in ms:
            for b in impulse:
                candidates = [u/v for u in a for v in b]
                ratios.append((min(candidates),max(candidates)))
        return tuple((op(x[0] for x in ratios),op(x[1] for x in ratios)) for op in (min,max))

    impulse = bounds(center[0],force)
    offsets = None
    moments = tuple(bounds(c,moment) for c in center[1:])
    if impulse[0][0]>0:
        offsets = tuple(map(quotient,moments))
    impulse = (tuple(max(Q(),x) for x in impulse[0]),impulse[1])
    return dict(impulse_N_s=impulse,centered_moment_N_m_s=moments,offset_m=offsets,
                sign_crossings=switches,impulse_center_N_s=center[0],
                panel_squares=tuple(terms),path=(times,curve,panels,W,K,len(previous[0])))


def attribute_impulse(before,after,*,bits=128):
    """Signed changes of center and radius for two like-for-like audits."""
    if before["path"]!=after["path"] or type(bits) is not int or bits<1:
        raise ValueError("matching paths and positive integer bits required")
    terms = {key:[Q(),Q()] for key in ("compliance","variance","switch")}
    for left,right in zip(before["panel_squares"],after["panel_squares"],strict=True):
        x,y = sum(left),sum(right)
        if not x and not y:
            continue
        a,b = _root(x,bits)
        c,d = _root(y,bits)
        if not a+c:
            raise ArithmeticError("increase bits to separate the positive root sum from zero")
        for bounds,u,v in zip(terms.values(),left,right):
            lo,hi = sorted(((v-u)/(a+c),(v-u)/(b+d)))
            bounds[0] += lo
            bounds[1] += hi
    return dict(center_N_s=after["impulse_center_N_s"]-before["impulse_center_N_s"],
                radius_terms_N_s={name:tuple(pair) for name,pair in terms.items()})
