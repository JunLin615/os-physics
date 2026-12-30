"""Bound far temperature contrasts under one calibrated axial sensitivity."""

from fractions import Fraction as F
from math import isfinite

from .fin_pair import solve as uniform


def _number(v):
    if type(v) not in (int,float) or not isfinite(v):
        raise ValueError("supply finite numbers for sensitivity and query weights")
    return F(str(v))


def _dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def _support(bins, centroid, values):
    """Maximise one objective on capped masses with a centroid interval."""
    x,lo,hi = zip(*bins)

    def fill(score, sign):
        weights = list(lo)
        left = 1-sum(lo)
        for i in sorted(range(len(x)),key=lambda i:(score[i],sign*x[i]),reverse=True):
            take = min(left,hi[i]-lo[i])
            left -= take
            weights[i] += take
        return weights

    p = fill(values,1)
    centre = _dot(x,p)
    if centroid[0] <= centre <= centroid[1]:
        return _dot(p,values),p
    # Increase lambda in c_i + lambda*z_i to move towards the
    # violated face. The order changes only at pair intersections.
    sign = 1 if centre<centroid[0] else -1
    z = [sign*a for a in x]
    target = centroid[0] if sign==1 else -centroid[1]
    if _dot(z,fill(z,sign)) < target:
        raise ValueError("centroid interval incompatible with sensitivity bounds")
    breaks = {(values[j]-values[i])/(z[i]-z[j])
              for i in range(len(x)) for j in range(i)}
    prices = sorted({F(0)} | {b for b in breaks if b>=0})
    lo_idx,hi_idx = 0,len(prices)-1
    while lo_idx<=hi_idx:
        mid = (lo_idx+hi_idx)//2
        score = [v+prices[mid]*a for v,a in zip(values,z)]
        before,after = fill(score,-sign),fill(score,sign)
        a,b = _dot(z,before),_dot(z,after)
        if b<target:
            lo_idx = mid+1
        elif a>target:
            hi_idx = mid-1
        else:
            f = (target-a)/(b-a) if b>a else F(0)
            weights = [u+f*(v-u) for u,v in zip(before,after)]
            return _dot(weights,values),weights
    raise ArithmeticError("centroid crossing not found")


def solve(*, times_s, near_K, ambient_K, length_m, near_width_m, far_bins,
          diffusivity_m2_s, loss_per_s, contrasts, centroid_m=None,
          near_error_K=0., tip_pairs=4, width_pairs=32, clock_Hz=None):
    """Use [left_m,right_m,min_mass,max_mass] bins and rows of signed sample weights."""
    if not isinstance(far_bins,list) or not far_bins or not isinstance(contrasts,list) or not contrasts:
        raise ValueError("need at least one far sensor bin and one contrast")
    bins = []
    end = 0
    for row in far_bins:
        if not isinstance(row,list) or len(row)!=4:
            raise ValueError("use [left_m,right_m,min_mass,max_mass] per bin")
        l,r,a,b = map(_number,row)
        if not (0<l<r<_number(length_m) and l>=end and 0<=a<=b<=1):
            raise ValueError("use ordered disjoint interior bins with ordered mass limits in [0,1]")
        bins.append(((l+r)/2,a,b))
        end = r
    if not sum(a for _,a,b in bins)<=1<=sum(b for _,a,b in bins):
        raise ValueError("bin masses must allow a unit total")
    centroid = (bins[0][0],bins[-1][0])
    if centroid_m is not None:
        if not isinstance(centroid_m,list) or len(centroid_m)!=2:
            raise ValueError("give two ordered centroid limits")
        centroid = tuple(map(_number,centroid_m))
        if centroid[0]>centroid[1]:
            raise ValueError("reversed centroid limits")
    rows = []
    for c in contrasts:
        if not isinstance(c,list) or len(c)!=len(times_s):
            raise ValueError("give one weight per time for each contrast")
        rows.append(list(map(_number,c)))
    costs = [[] for c in rows]
    for (x,_,_),bin_ in zip(bins,far_bins):
        width = _number(bin_[1])-_number(bin_[0])
        data = uniform(times_s=times_s,near_K=near_K,ambient_K=ambient_K,length_m=length_m,
                       position_m=float(x),near_width_m=near_width_m,far_width_m=float(width),
                       diffusivity_m2_s=diffusivity_m2_s,loss_per_s=loss_per_s,
                       near_error_K=near_error_K,tip_pairs=tip_pairs,width_pairs=width_pairs,
                       clock_Hz=clock_Hz)
        signal = list(map(F,data["far_K"]))
        radius = list(map(F,data["radius_K"]))
        for cost,c in zip(costs,rows):
            cost.append((_dot(c,signal),_dot(map(abs,c),radius)))
    result = []
    for cost in costs:
        record = {}
        for sign,key in [(-1,"lower"),(1,"upper")]:
            price,mass = _support(bins,centroid,[sign*v+e for v,e in cost])
            record[key] = dict(value_K=float(sign*price),mass=list(map(str,mass)),
                               radius_K=float(_dot(mass,[e for _,e in cost])))
        result.append(record)
    return dict(contrasts=result)
