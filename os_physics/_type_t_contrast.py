"""Project two Type T query voltages under one gain, offset and moving reference."""

from fractions import Fraction as F

from ._type_t_drift import _cut
from .type_t import emf, temperature


def _eliminate(rows):
    # A+B*h+C*x+D*y >= 0. Compare every lower bound on h with
    # every upper bound, retaining the strongest parallel planes.
    planes = {}
    for a,b,c,d in rows:
        key = b,c,d
        planes[key] = min(planes.get(key,a), a)
    low, high = [], []
    for (b,c,d),a in planes.items():
        if b == 0:
            yield a,c,d
        else:
            (low if b>0 else high).append(tuple(F(v)/abs(b) for v in (a,c,d)))
    for left in low:
        for right in high:
            yield tuple(x+y for x,y in zip(left,right))


def _project(loci, signals, max_shift):
    (p, _, (l1,u1)), (q, _, (l2,u2)) = loci
    rows = [(-min(p)[0],1,0,0),(max(p)[0],-1,0,0)]
    bounds = []
    for i, ((points, constraints, _), (lo,hi)) in enumerate(zip(loci,signals)):
        bounds.append((min(lo*h+w for h,w in points), max(hi*h+w for h,w in points)))
        for a,b,c in constraints:
            if c:
                # Eliminate w from X-y_high*h <= w <= X-y_low*h.
                rows.append((a,b-c*(lo if c>0 else hi),c*(1-i),c*i))
    # Shared offset and rate each restrict the difference between w's.
    # The difference of two independent intervals is itself an interval.
    (a,b), (c,d) = signals
    rows.extend([(min(max_shift,u2-l1),d-a,1,-1),
                 (min(max_shift,u1-l2),b-c,-1,1)])
    (x0,x1),(y0,y1) = bounds
    rectangle = [(x0,y0),(x1,y0),(x1,y1),(x0,y1)]
    return _cut(rectangle,_eliminate(rows)), bounds


def compare(loci, signals, max_shift, panels):
    polygon, bounds = _project(loci, signals, max_shift)
    return evaluate(polygon,bounds,panels)


def evaluate(polygon,bounds,panels):
    """Bound inverse-EMF temperature changes over a single convex polygon."""
    out = dict(polygon_uV=[[float(x),float(y)] for x,y in polygon], difference_K=None)
    if any(lo<emf(-200.) or hi>emf(400.) for lo,hi in bounds):
        return out

    def value(x):
        return temperature(float(x))

    # Difference is strictly increasing in y and decreasing in x.
    # Bound interpolation error on every boundary edge independently.
    samples = []
    radius = F(0)
    for (x,y),(u,v) in zip(polygon,polygon[1:]+polygon[:1]):
        radius = max(radius, ((u-x)**2+(v-y)**2)/(16*15**3*panels**2))
        for i in range(panels):
            t = F(i,panels)
            a,b = value(x+t*(u-x)),value(y+t*(v-y))
            samples.append((b-a,a,b))
    lo,hi = min(samples),max(samples)
    (x0,x1),(y0,y1) = bounds
    out.update(independent_K=[value(y0)-value(x1),value(y1)-value(x0)],
               witnesses_C=[list(lo[1:]),list(hi[1:])], interpolation_K=float(radius),
               difference_K=[lo[0]-float(radius),hi[0]+float(radius)])
    return out
