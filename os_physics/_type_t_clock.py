"""A common acquisition shift between Type T voltages and terminal checks."""

from fractions import Fraction as F

from ._type_t_drift import _cut, _standard, _witness
from .type_t import emf, temperature


def _eliminate(forms):
    """Eliminate the first unknown in affine nonnegative constraints."""
    low, high = set(), set()
    result = {}
    def add(a,*coeff):
        scale = next((abs(F(x)) for x in coeff if x),F(1))
        key = tuple(x/scale for x in coeff)
        result[key] = min(result.get(key,a/scale),a/scale)
    for a,c,*rest in forms:
        if not c:
            add(a,*rest)
        else:
            (low if c>0 else high).add(tuple(F(x)/abs(c) for x in (a,*rest)))
    for lower in low:
        for upper in high:
            add(*(x+y for x,y in zip(lower,upper)))
    return [(a,*key) for key,a in result.items()]


def _prune(forms,box):
    """Discard only inequalities nonnegative on the entire external box."""
    for a,*coeff in forms:
        if a+sum(min(c*l,c*r) for c,(l,r) in zip(coeff,box))<0:
            yield (a,*coeff)


def _rows(rows, ref, offsets, rate, l, r, query=None, pair=None):
    # Variables z=-offset/gain, shift, h=1/gain and optionally w=z+R(query)
    # or two hot EMFs. Use a terminal interval for each measured voltage.
    zero = (0,0) if pair else (0,)
    yield 0,1,0,offsets[1],*zero
    yield 0,-1,0,-offsets[0],*zero
    yield -l,0,1,0,*zero
    yield r,0,-1,0,*zero
    terms = [(t,low,high,zero) for t,low,high in rows]
    if query is not None:
        terms.append((query,(0,0,-1),(0,0,-1),(1,)))
    if pair:
        for (t,(low,high)),basis in zip(pair,[(1,0),(0,1)]):
            terms.append((t,(0,-high,-1),(0,-low,-1),basis))
    for t,(a,b,c),(u,v,k),i in terms:
        yield ref[1]-a,-c,0,-b,*(-x for x in i)
        yield u-ref[0],k,0,v,*i
        for s,_,(d,e,f),j in terms:
            # Standards and queries have c=-1, terminal checks have c=0.
            # The delay t-s+(f-c)*shift has fixed sign in this cell.
            slope = f-c
            q = rate if t-s+slope*(l+r)/2>=0 else -rate
            yield d-a+q*(t-s),f-c,q*slope,e-b,*(y-x for x,y in zip(i,j))


def _intervals(cells):
    ranges = []
    for _,_,poly in cells:
        a,b = min(poly)[0],max(poly)[0]
        if ranges and ranges[-1][1]>=a:
            ranges[-1][1] = max(b,ranges[-1][1])
        else:
            ranges.append([a,b])
    return [list(map(str,p)) for p in ranges]


def fit(source, ref, gain, offsets, rows, checks, queries, times, rate, shift, contrast):
    lo,hi = shift
    h0,h1 = 1/gain[1],1/gain[0]
    z = [-b*h for b in offsets for h in (h0,h1)]
    w0,w1 = min(z)+ref[0],max(z)+ref[1]

    def cells(data, query=None):
        marks = [t for t,(_,_,c),_ in data if not c]
        reads = [t for t,(_,_,c),_ in data if c]
        if query is not None:
            reads.append(query)
        cuts = sorted({s-t for s in marks for t in reads if lo<s-t<hi})
        for l,r in zip([lo]+cuts,cuts+[hi]):
            forms = list(_rows(data,ref,offsets,rate,l,r,query))
            reduced = _eliminate(forms)
            if query is None:
                box = [(l,h0),(r,h0),(r,h1),(l,h1)]
                poly = _cut(box, sorted((a,b,c) for a,b,c,_ in reduced))
            else:
                box = [(h0,w0),(h1,w0),(h1,w1),(h0,w1)]
                poly = _cut(box,sorted(_eliminate(reduced)))
            if poly:
                yield forms,reduced,poly

    regions = list(cells(rows))
    out = dict(source=source,feasible=bool(regions),shift_s=_intervals(regions))
    if not regions:
        return out
    h = [y for _,_,poly in regions for _,y in poly]
    out.update(gain=[float(1/max(h)),float(1/min(h))],queries={},holdouts={})
    extra = []
    for k,hot,y in checks:
        term = _standard(times[k],hot,y)
        extra.append(term)
        windows = _intervals(cells(rows+[term]))
        out["holdouts"][k] = dict(compatible=bool(windows),shift_s=windows)
    if extra:
        out["joint_shift_s"] = _intervals(cells(rows+extra))
    out["joint_compatible"] = bool(out.get("joint_shift_s")) if extra else None
    ranges = {}
    for k,signal in queries.items():
        choices = list(cells(rows,times[k]))
        bounds,witnesses = [],[]
        for fn,y in zip((min,max),signal):
            value,h,w,index = fn((y*h+w,h,w,i) for i,(_,_,p) in enumerate(choices) for h,w in p)
            forms,reduced,_ = choices[index]
            delta = max(-(a+c*h+d*w)/b for a,b,c,d in reduced if b>0)
            projected = [(a+b*delta+d*w,c,j) for a,j,b,c,d in forms]
            shifted = [(s-j*delta,(a,b,j),upper) for s,(a,b,j),upper in rows]
            witness = _witness((h,w),times[k]+delta,projected,shifted,ref,rate)
            witness["shift_s"] = str(delta)
            witnesses.append(witness)
            bounds.append(value)
        ranges[k] = bounds
        supported = emf(-200.)<=bounds[0] and bounds[1]<=emf(400.)
        out["queries"][k] = dict(hot_emf_uV=list(map(float,bounds)), witnesses=witnesses,
                                 hot_C=[temperature(float(v)) for v in bounds] if supported else None)
    if contrast:
        from ._type_t_contrast import evaluate
        keys = contrast["first"],contrast["second"]
        pair = [(times[k],queries[k]) for k in keys]
        bounds = [ranges[k] for k in keys]
        (x0,x1),(y0,y1) = bounds
        box = [(x0,y0),(x1,y0),(x1,y1),(x0,y1)]
        marks = [t for t,(_,_,c),_ in rows if not c]
        reads = [t for t,(_,_,c),_ in rows if c]+[t for t,_ in pair]
        cuts = sorted({s-t for s in marks for t in reads if lo<s-t<hi})
        pieces = []
        for l,r in zip([lo]+cuts,cuts+[hi]):
            forms = list(_rows(rows,ref,offsets,rate,l,r,pair=pair))
            domain = [(h0,h1),*bounds]
            reduced = _eliminate(forms)
            if l==r:
                planes = [(a+d*l,*coeff) for a,d,*coeff in reduced]
            else:
                # Restore the external bounds when their coordinate
                # is about to be eliminated.
                active = list(_prune(reduced,[(l,r),*domain]))
                active.extend([(-l,1,0,0,0),(r,-1,0,0,0)])
                planes = _eliminate(active)
            active = list(_prune(planes,domain))
            active.extend([(-h0,1,0,0),(h1,-1,0,0)])
            poly = _cut(box,sorted(_eliminate(active)))
            if poly:
                result = evaluate(poly,bounds,contrast["panels"])
                windows = [[str(max(l,F(a))),str(min(r,F(b)))] for a,b in out["shift_s"]
                           if F(a)<=r and F(b)>=l]
                pieces.append(dict(result,shift_s=windows))
        span = None
        if all(p["difference_K"] is not None for p in pieces):
            span = [fn(p["difference_K"][i] for p in pieces) for i,fn in enumerate((min,max))]
        out["contrast"] = dict(pieces=pieces,difference_K=span)
    return out
