"""Exact pressure-ball center and variance from a frozen guide end trace."""
from fractions import Fraction as Q
from functools import lru_cache
from math import lcm

import numpy as np

from .elastic_roundoff import _number


@lru_cache(maxsize=8)
def _cells(p,n):
    # P_j at rational cell edges by the three-term recurrence.
    values = []
    for i in range(n+1):
        x = Q(2*i-n,n)
        row = [Q(1),x]
        for j in range(1,p+1):
            row.append(((2*j+1)*x*row[j]-j*row[j-1])/(j+1))
        values.append([x]+[(row[j+1]-row[j-1])/(2*j+1) for j in range(1,p+1)])
    avg = np.diff(np.array(values,dtype=object),axis=0)*Q(n,2)
    return _integers(avg)


def _integers(a):
    denominator = lcm(*(x.denominator for x in a.flat))
    return np.array([[int(v*denominator) for v in row] for row in a],dtype=object),denominator


def face(width_m, stiffness_N_m3, pixels, end_m, *, nx, ny, free_m=0, skew_m=0,
         axial_shift_m=(0,0)):
    """Re-evaluate a guide snapshot, keeping the supplied normal components.

    end_m is the square Ritz coefficient array of axial end displacement.
    axial_shift_m gives free axial differences across the full y and z
    spans (length * width * strain gradient). Inputs can be Fractions.
    Returns exact signed pixel means, center loads and squared discrepancy.
    """
    W,K,a,b,d,s = map(_number,(width_m,stiffness_N_m3,nx,ny,free_m,skew_m))
    gy,gz = map(_number,axial_shift_m)
    n = pixels
    u = np.array([list(map(_number,row)) for row in end_m],dtype=object)
    if W<=0 or K<=0 or type(n) is not int or n<1:
        raise ValueError("positive width, stiffness and integer pixels required")
    if u.ndim!=2 or len(u)<2 or len(u)!=u.shape[1]:
        raise ValueError("square endpoint coefficient array of degree at least one required")
    p = len(u)-1
    transform = np.eye(p+1,dtype=object)
    transform[:2,:2] = [[Q(1,2),Q(1,2)],[-Q(1,2),Q(1,2)]]
    for j in range(2,p+1):
        transform[j-2,j] = -1
    coeff = (transform @ u @ transform.T)*a
    coeff[0,0] += d
    coeff[1,0] += a*gy/2
    coeff[0,1] += (a*gz+b*s)/2
    matrix,den = _integers(coeff)
    avg,scale = _cells(p,n)
    raw = avg @ matrix @ avg.T
    denom = den*scale**2
    means = tuple(tuple(Q(x,denom) for x in row) for row in raw)
    # Signed means determine the active set. At pixel scale the center
    # pressure is K/2 times (d + |mean|), where d is the smooth field.
    constant = abs(raw)
    arms = np.array([2*i+1-n for i in range(n)],dtype=object)
    smooth = (coeff[0,0],W*coeff[1,0]/6,W*coeff[0,1]/6)
    pixel = (Q(constant.sum(),n*n*denom),
             W*Q(arms @ constant.sum(axis=1),2*n**3*denom),
             W*Q(arms @ constant.sum(axis=0),2*n**3*denom))
    loads = tuple(K*W**2*(x+y)/2 for x,y in zip(smooth,pixel))
    square = sum(v*v/((2*i+1)*(2*j+1)) for (i,j),v in np.ndenumerate(coeff))
    variance = W**2*(square-Q((raw*raw).sum(),n*n*denom**2))
    return means,loads,variance


def probe(width_m, stiffness_N_m3, means_m):
    """Exact passive pixel reaction, first moments and pressure center.

    Only positive mean penetrations are active. This one-way readout
    does not change the trace. The center is absent at zero force.
    """
    W,K = map(_number,(width_m,stiffness_N_m3))
    means = tuple(tuple(map(_number,row)) for row in means_m)
    n = len(means)
    if W<=0 or K<=0 or not n or any(len(row)!=n for row in means):
        raise ValueError("positive width, stiffness and a square pixel grid required")
    arm = tuple(W*Q(2*i+1-n,2*n) for i in range(n))
    area = (W/n)**2
    force,y,z = Q(),Q(),Q()
    active = []
    for i,row in enumerate(means):
        for j,value in enumerate(row):
            if value>0:
                active.append((i,j))
                f = K*area*value
                force += f
                y += arm[i]*f
                z += arm[j]*f
    return dict(active=tuple(active),force_N=force,moment_N_m=(y,z),
                center_m=(y/force,z/force) if force else None)


def probe_changes(width_m, stiffness_N_m3, baseline_m, increments_m):
    """Average passive pixel changes over all orders of fixed mean errors.

    Supply a mapping from source to a signed square array in m. Returns
    exact rational contributions. Cost grows exponentially in source count.
    Center contributions use the endpoint quotient identity, even when
    intermediate states have no center.
    """
    from math import comb

    def grid(rows):
        return np.array([list(map(_number, row)) for row in rows], dtype=object)

    base = grid(baseline_m)
    initial = probe(width_m, stiffness_N_m3, base)
    changes = [grid(rows) for rows in increments_m.values()]
    if any(a.shape != base.shape for a in changes):
        raise ValueError("increments must match the baseline grid")
    m = len(changes)
    states = [initial]
    for mask in range(1, 1 << m):
        means = base.copy()
        for i, delta in enumerate(changes):
            if mask & (1 << i):
                means += delta
        states.append(probe(width_m, stiffness_N_m3, means))
    final = states[-1]
    terms = {}
    for i, name in enumerate(increments_m):
        entered = left = force = Q()
        moments = [Q(), Q()]
        bit = 1 << i
        for mask, old in enumerate(states):
            if mask & bit:
                continue
            new = states[mask | bit]
            # Each subset precedes this term in k! (m-k-1)! permutations.
            weight = Q(1, m * comb(m - 1, mask.bit_count()))
            before, after = set(old["active"]), set(new["active"])
            entered += weight * len(after - before)
            left += weight * len(before - after)
            force += weight * (new["force_N"] - old["force_N"])
            for j in range(2):
                moments[j] += weight * (new["moment_N_m"][j] - old["moment_N_m"][j])
        center = None
        if initial["force_N"] and final["force_N"]:
            center = tuple((v - c * force) / final["force_N"]
                           for v, c in zip(moments, initial["center_m"]))
        terms[name] = dict(entered=entered, left=left, force_N=force,
                           moment_N_m=tuple(moments), center_m=center)
    return dict(initial=initial, final=final, contributions=terms)


def probe_range(width_m, stiffness_N_m3, means_m, radius_m, *, shared=False):
    """Exact marginal ranges for passive pixels with prescribed mean errors.

    A single nonnegative radius applies either independently to each
    penetration or as one common additive shift. Center ranges condition
    on positive force. Axis extrema need not occur at the same load.
    """
    w, k, radius = map(_number, (width_m, stiffness_N_m3, radius_m))
    means = tuple(tuple(map(_number, row)) for row in means_m)
    n = len(means)
    if w <= 0 or k <= 0 or not n or any(len(row) != n for row in means):
        raise ValueError("positive width, stiffness and a square pixel grid required")
    if type(shared) is not bool or radius < 0:
        raise ValueError("expected a boolean shared flag and nonnegative radius")
    arm = [w*Q(2*i+1-n, 2*n) for i in range(n)]
    scale = k*(w/n)**2
    cells = [(d,arm[i],arm[j]) for i,row in enumerate(means) for j,d in enumerate(row)]
    lo = [max(Q(),d-radius) for d,_,_ in cells]
    hi = [max(Q(),d+radius) for d,_,_ in cells]
    return _ranges(cells,lo,hi,scale,shared,radius)


def probe_budget(width_m, stiffness_N_m3, computed_m, errors_m):
    """Bound an ideal passive readout from signed computed-minus-ideal terms.

    Each named term is a full pixel grid. Return the exact correction
    and the box obtained by retaining magnitudes only, per pixel.
    """
    w,k = map(_number,(width_m,stiffness_N_m3))
    values = np.array([list(map(_number,row)) for row in computed_m],dtype=object)
    n = len(values)
    if not n or values.shape != (n,n) or min(w,k) <= 0 or not errors_m:
        raise ValueError("positive width and stiffness, square grid and error terms required")
    signed = np.full_like(values,Q())
    radius = signed.copy()
    for rows in errors_m.values():
        delta = np.array([list(map(_number,row)) for row in rows],dtype=object)
        if delta.shape != values.shape:
            raise ValueError("each error term must match the pixel grid")
        signed += delta
        radius += abs(delta)
    arm = [w*Q(2*i+1-n,2*n) for i in range(n)]
    cells = [(d,arm[i],arm[j]) for (i,j),d in np.ndenumerate(values)]
    lower = values-radius
    upper = values+radius
    lo = [max(Q(),v) for v in lower.flat]
    hi = [max(Q(),v) for v in upper.flat]
    return dict(error_m=signed.tolist(),radius_m=radius.tolist(),
                corrected=probe(w,k,values-signed),
                magnitude_only=_ranges(cells,lo,hi,k*(w/n)**2,False,None))


def _ranges(cells,lo,hi,scale,shared,radius):
    total = (sum(lo),sum(hi))
    result = dict(active=tuple(sum(x>0 for x in v) for v in (lo,hi)),
                  force_N=tuple(scale*x for x in total), zero_possible=not total[0],
                  moment_N_m=[], positive_center_m=[] if total[1] else None)

    for axis in (1,2):
        base = sum(v*cell[axis] for cell,v in zip(cells,lo))
        moments = [base]
        centers = [base/total[0]] if total[0] else []
        if shared:
            # Between two openings the load and moment are affine in shift.
            # Sweep from high to low, removing cells as their force hits zero.
            active = sorted((row[0],row[axis]) for row in cells if row[0]+radius>0)
            weight = total[1]
            moment = sum(v*row[axis] for row,v in zip(cells,hi))
            slope = sum(a for _,a in active)
            shift = radius
            for i,(d,a) in enumerate(active):
                moments.append(moment)
                if weight:
                    centers.append(moment/weight)
                if -d <= -radius:
                    break
                delta = -d-shift
                moment += delta*slope
                weight += delta*(len(active)-i)
                slope -= a
                shift = -d
        else:
            increments = sorted((row[axis],v-u) for row,u,v in zip(cells,lo,hi))
            # For a minimum ratio, arms below the optimum take high weights,
            # those above take low weights. Reverse this for a maximum.
            for ordered in (increments,reversed(increments)):
                moment, weight = base, total[0]
                for a,extra in ordered:
                    weight += extra
                    moment += a*extra
                    moments.append(moment)
                    if weight:
                        centers.append(moment/weight)
        result["moment_N_m"].append((scale*min(moments),scale*max(moments)))
        if centers:
            result["positive_center_m"].append((min(centers),max(centers)))
    return result
