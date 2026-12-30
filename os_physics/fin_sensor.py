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
          near_error_K=0., tip_pairs=4, width_pairs=32, clock_Hz=None, quantum_K=0.,
          subtract_initial=False, near_lag_s=0., far_lag_s=0., lag_cells=None,
          clock_uncertainty=None, baseline_lags_s=None):
    """Use [left_m,right_m,min_mass,max_mass] bins and rows of signed sample weights."""
    options = dict(times_s=times_s,near_K=near_K,ambient_K=ambient_K,length_m=length_m,
                   near_width_m=near_width_m,far_bins=far_bins,diffusivity_m2_s=diffusivity_m2_s,
                   loss_per_s=loss_per_s,contrasts=contrasts,centroid_m=centroid_m,
                   near_error_K=near_error_K,tip_pairs=tip_pairs,width_pairs=width_pairs,
                   clock_Hz=clock_Hz,quantum_K=quantum_K,subtract_initial=subtract_initial,
                   clock_uncertainty=clock_uncertainty)
    if baseline_lags_s is not None and (not isinstance(baseline_lags_s,list)
                                        or len(baseline_lags_s)!=2):
        raise ValueError("baseline_lags_s requires one near and one far lag")
    if lag_cells is not None:
        from ._fin_lag_cover import cover, paired
        if baseline_lags_s is not None:
            return paired(near_lag_s,far_lag_s,baseline_lags_s,lag_cells,options)
        return cover(near_lag_s,far_lag_s,lag_cells,**options)
    response = _response(near_lag_s,far_lag_s,**options)
    if baseline_lags_s is not None:
        response = _difference(response,_response(*baseline_lags_s,**options))
    return _bounds(**response)


def _response(near_lag_s,far_lag_s,*,times_s,near_K,ambient_K,length_m,near_width_m,far_bins,
              diffusivity_m2_s,loss_per_s,contrasts,centroid_m,near_error_K,tip_pairs,
              width_pairs,clock_Hz,quantum_K,subtract_initial,clock_uncertainty):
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
    half = _number(quantum_K)/2
    if type(subtract_initial) is not bool or (subtract_initial and
            (not half or not len(near_K) or near_K[0]!=ambient_K)):
        raise ValueError("subtract_initial requires rounded changes starting at ambient")
    if half and near_lag_s and not subtract_initial:
        raise ValueError("near lag requires an exact initial value under rounding")
    half_interval = 2*half if subtract_initial else half
    if half<0 or (half and any(_number(v)<=half_interval for v in near_K)):
        raise ValueError("need nonnegative quantum and strictly positive knot intervals")
    timed = clock_uncertainty is not None
    if timed and half and not subtract_initial:
        raise ValueError("clock uncertainty requires an exact initial value under rounding")
    costs = [[] for c in rows]
    residuals = [[] for c in rows]
    for (x,_,_),bin_ in zip(bins,far_bins):
        width = _number(bin_[1])-_number(bin_[0])
        data = uniform(times_s=times_s,near_K=near_K,ambient_K=ambient_K,length_m=length_m,
                       position_m=float(x),near_width_m=near_width_m,far_width_m=float(width),
                       diffusivity_m2_s=diffusivity_m2_s,loss_per_s=loss_per_s,
                       near_error_K=near_error_K,tip_pairs=tip_pairs,width_pairs=width_pairs,
                       clock_Hz=clock_Hz,knot_weights=contrasts if half or timed else None,
                       timing_derivatives=timed,
                       near_lag_s=near_lag_s,far_lag_s=far_lag_s)
        if timed:
            from ._fin_timing import budget
            grad,error = budget(times_s,near_K,contrasts,clock_uncertainty,quantum_K,data)
        signal = list(map(F,data["far_K"]))
        radius = list(map(F,data["radius_K"]))
        for i,(cost,c) in enumerate(zip(costs,rows)):
            bound = _dot(map(abs,c),radius)
            coefficients = []
            if half:
                bound += half_interval*_dot(map(abs,c),map(F,data["image_fraction"]))
                coefficients = [half*F(v) for v in data["knot_sensitivities"][i]]
                if subtract_initial:
                    coefficients[0] -= sum(coefficients)
            if timed:
                residuals[i].append(F(error[i]))
                bound += F(error[i])
                coefficients.extend(map(F,grad[i]))
            cost.append((_dot(c,signal),bound,coefficients))
    return dict(costs=costs,residuals=residuals,bins=bins,centroid=centroid,
                split=len(times_s) if half else 0,timed=timed)


def _difference(a,b):
    """Difference on identical grids and profiles, before maximising any error."""
    costs = [[(x-y,r+s,[u-v for u,v in zip(g,h)])
              for (x,r,g),(y,s,h) in zip(left,right)]
             for left,right in zip(a["costs"],b["costs"])]
    residuals = [[x+y for x,y in zip(left,right)]
                 for left,right in zip(a["residuals"],b["residuals"])]
    return dict(a,costs=costs,residuals=residuals)


def _bounds(*,costs,residuals,bins,centroid,split,timed):
    result = []
    for cost,residual in zip(costs,residuals):
        record = {}
        columns = list(zip(*(a for _,_,a in cost)))
        fixed = all(a==b for _,a,b in bins)
        # With an exactly known profile, combine the contributions
        # BEFORE taking absolute values. Otherwise use a convex upper
        # bound with one set of mass variables for the whole contrast.
        if fixed:
            shared = sum(abs(_dot(col,[a for _,a,b in bins])) for col in columns)
            charges = [shared]*len(bins)
        else:
            charges = [sum(map(abs,a)) for _,_,a in cost]
        radii = [e+debit for (_,e,_),debit in zip(cost,charges)]
        for sign,key in [(-1,"lower"),(1,"upper")]:
            price,mass = _support(bins,centroid,[sign*v+e for (v,_,_),e in zip(cost,radii)])
            record[key] = dict(value_K=float(sign*price),mass=list(map(str,mass)),
                               radius_K=float(_dot(mass,radii)))
            if split or timed:
                contributions = [abs(_dot(col,mass)) for col in columns]
                record[key].update(knot_radius_K=float(sum(contributions[:split])),
                                   profile_relaxation_K=float(_dot(mass,charges)-sum(contributions)))
                if timed:
                    record[key].update(clock_linear_K=float(sum(contributions[split:])),
                                       clock_remainder_K=float(_dot(mass,residual)))
        result.append(record)
    return dict(contrasts=result)
