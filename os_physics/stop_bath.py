"""Steady thermal feedback from a single compliant support on a named part."""
from copy import deepcopy
import math

from scipy.optimize import brentq

from . import solve as forward


def solve(model, anchor, source, bath_K, background_W_m2K, slope_W_m2K_N,
          bracket_N, tolerance_N=1e-7):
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

    def evaluate(load):
        h = background_W_m2K+slope_W_m2K_N*load
        thermal["thermal_baths"] = dict(baths)
        if h:
            thermal["thermal_baths"][anchor] = dict(h_W_m2K=h,bath_K=bath_K)
        result = forward(case)
        face = result["anchors"][anchor]
        actual = -face["stop_resultant"]["normal_force_N"]
        row = dict(trial_N=load,compression_N=actual,mismatch_N=actual-load,h_W_m2K=h,
                   mean_temperature_K=face["mean_temperature_K"],
                   heat_W=result["fields"]["thermal_baths"][-1]["heat_W"] if h else 0.)
        return result,row

    def residual(load):
        _,row = evaluate(load)
        trace.append(row)
        return row["mismatch_N"]

    low,high = bracket_N
    a,b = residual(low),residual(high)
    if a*b>0:
        raise ValueError(f"stop_bath needs a sign change; endpoint mismatches {a:g}, {b:g} N")
    root = brentq(residual,low,high,xtol=tolerance_N*.01)
    result,row = evaluate(root)
    if abs(row["mismatch_N"])>tolerance_N:
        raise RuntimeError("unresolved force-conductance balance; check bracket and tolerance")
    return dict(source=source,anchor=anchor,trace=trace,result=result,**row)
