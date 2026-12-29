"""Steady thermal feedback from a single compliant support on a named part."""
from copy import deepcopy
import math

from scipy.optimize import brentq

from . import solve as forward


def solve(model, anchor, source, bath_K, background_W_m2K, slope_W_m2K_N,
          bracket_N, tolerance_N=1e-7, interior_N=None, differences=None):
    """Uniform patch coefficient h = background + slope times total compression."""
    if not isinstance(source,str) or not source.strip():
        raise ValueError("describe the support conductance law source")
    if (model.get("kind")!="parts" or not model.get("thermal")
            or model["thermal"].get("times_s") is not None):
        raise ValueError("stop_bath needs a steady thermal parts model")
    if "gap_m" not in model["anchors"].get(anchor,{}).get("stop",{}):
        raise ValueError("choose an anchor carrying a unilateral stop")
    if (not isinstance(bracket_N,list) or len(bracket_N)!=2
            or any(type(x) not in (float,int) or not math.isfinite(x)
                   for x in [*bracket_N,bath_K,background_W_m2K,slope_W_m2K_N,tolerance_N])
            or not 0<=bracket_N[0]<bracket_N[1] or min(background_W_m2K,slope_W_m2K_N)<0
            or min(bath_K,tolerance_N)<=0):
        raise ValueError("check increasing nonnegative force bracket, bath, coefficient and tolerance")
    case = deepcopy(model)
    thermal = case["thermal"]
    baths = thermal.get("thermal_baths") or {}
    if anchor in baths:
        raise ValueError("remove the existing thermal bath on the stop anchor")
    trace = []

    def evaluate(load, temperature=bath_K):
        h = background_W_m2K+slope_W_m2K_N*load
        thermal["thermal_baths"] = dict(baths)
        if h:
            thermal["thermal_baths"][anchor] = dict(h_W_m2K=h,bath_K=temperature)
        result = forward(case)
        face = result["anchors"][anchor]
        actual = -face["stop_resultant"]["normal_force_N"]
        row = dict(trial_N=load,compression_N=actual,mismatch_N=actual-load,h_W_m2K=h,
                   mean_temperature_K=face["mean_temperature_K"],
                   heat_W=result["fields"]["thermal_baths"][-1]["heat_W"] if h else 0.)
        return result,row

    cache = {}
    def residual(load):
        if load not in cache:
            _,row = evaluate(load)
            trace.append(row)
            cache[load] = row["mismatch_N"]
        return cache[load]

    if differences is not None:
        if (not isinstance(differences,dict) or set(differences)!={"load_N","bath_K"}
                or any(type(v) not in (float,int) or not 0<v<math.inf for v in differences.values())
                or not 0<bath_K-differences["bath_K"]<bath_K):
            raise ValueError("give positive load_N and bath_K increments, keeping temperature positive")

    def solution(root):
        result,row = evaluate(root)
        if abs(row["mismatch_N"])>tolerance_N:
            raise RuntimeError("unresolved force-conductance balance; check bracket and tolerance")
        if differences is not None:
            df,dt = differences["load_N"],differences["bath_K"]
            lo,hi = max(0.,root-df),root+df
            if not hi>lo:
                raise ValueError("unresolved load_N increment")
            lower = evaluate(lo)[1]["compression_N"]
            upper = evaluate(hi)[1]["compression_N"]
            cold = evaluate(root,bath_K-dt)[1]["compression_N"]
            hot = evaluate(root,bath_K+dt)[1]["compression_N"]
            gain = (upper-lower)/(hi-lo)
            direct = (hot-cold)/(2*dt)
            switch = min(lower,upper,cold,hot)==0 and max(lower,upper,cold,hot)>0
            row["response"] = dict(steps=differences,force_gain=gain,direct_N_K=direct,
                                   crosses_opening=switch,load_span_N=[lo,hi],
                                   coupled_N_K=None if switch or gain==1 else direct/(1-gain))
        return dict(result=result,**row)

    low,high = bracket_N
    if interior_N is None:
        a,b = residual(low),residual(high)
        if a!=0 and b!=0 and (a>0)==(b>0):
            raise ValueError(f"stop_bath needs a sign change; endpoint mismatches {a:g}, {b:g} N")
        root = brentq(residual,low,high,xtol=tolerance_N*.01)
        return dict(source=source,anchor=anchor,trace=trace,**solution(root))

    if (not isinstance(interior_N,list) or not interior_N
            or any(type(v) not in (int,float) or not low<v<high for v in interior_N)
            or sorted(set(interior_N))!=interior_N):
        raise ValueError("interior_N needs strictly increasing loads inside bracket_N")
    grid = [low,*interior_N,high]
    errors = [residual(v) for v in grid]
    roots = []
    for i,(load,error) in enumerate(zip(grid,errors)):
        if error==0:
            roots.append(load)
        elif i and errors[i-1]!=0 and (error>0)!=(errors[i-1]>0):
            roots.append(brentq(residual,grid[i-1],load,xtol=tolerance_N*.01))
    return dict(source=source,anchor=anchor,trace=trace,grid_N=grid,grid_mismatch_N=errors,
                count=len(roots),solutions=[solution(root) for root in roots])
