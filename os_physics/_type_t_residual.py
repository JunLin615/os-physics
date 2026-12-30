"""Smallest additional common reading radius for a fixed-terminal Type T study."""

from fractions import Fraction as F

from .type_t import temperature


def _minimum(lines, lo, hi):
    """Minimum of the upper envelope of affine functions over [lo, hi]."""
    hull = []
    for m,b in sorted(lines.items()):
        while hull:
            slope,base,left = hull[-1]
            cross = (base-b)/(m-slope)
            if left is None or cross>left:
                break
            hull.pop()
        hull.append((m,b,cross if hull else None))
    for m,_,left in hull:
        if m>=0:
            return lo if left is None else max(lo,min(hi,left))
    return hi


def diagnose(ref, gain, offsets, rows):
    """Price independent additive reading uncertainty. Keep priors unchanged."""
    lower = [(offsets[0],-ref[1],0,None)]
    upper = [(offsets[1],-ref[0],0,None)]
    for k,(a,b),(u,v) in rows:
        lower.append((u,-b,1,k))
        upper.append((v,-a,1,k))
    # Compare all lower and upper limits on the intercept. A standard
    # consumes one unit of radius, a prior none.
    lines = {F(0):F(0)}
    for a,b,i,_ in lower:
        for u,v,j,_ in upper:
            if i+j:
                slope,base = (b-v)/(i+j),(a-u)/(i+j)
                lines[slope] = max(lines.get(slope,base),base)
    g = _minimum(lines,*gain)
    e = max(m*g+b for m,b in lines.items())
    bottom = [(a+b*g-i*e,k) for a,b,i,k in lower]
    top = [(a+b*g+i*e,k) for a,b,i,k in upper]
    c = max(v for v,_ in bottom)
    r = max(ref[0],(offsets[0]-c)/g)
    return dict(minimum_extra_uV=float(e),exact_extra_uV=str(e),gain=float(g),
                reference_C=temperature(float(r)),offset_uV=float(c+g*r),
                lower_active=[k for v,k in bottom if v==c],
                upper_active=[k for v,k in top if v==c])
