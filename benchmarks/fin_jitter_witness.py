"""Attainable overlap tests for two lag boxes on the scored TC2 prefixes."""

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec

from os_physics import solve
from .fin_quantum import case, ideal_timer, records


def receivers(data):
    for a,b,u,v in data["far_bins"]:
        if u!=v or not np.isclose(b-a,data["near_width_m"],rtol=0,atol=1e-15):
            raise ValueError("need fixed masses and equal subspan widths")
        yield (a+b)/2,u


def direct(data,near,far,t,y):
    """Integrate the first-order filtered polygon against point image densities."""
    alpha,gamma = data["diffusivity_m2_s"],data["loss_per_s"]
    length = data["length_m"]
    dt = np.diff(t)
    slope = np.diff(y)/dt
    z = np.zeros_like(y)
    for i,h in enumerate(dt):
        z[i+1] = z[i]+(y[i]-z[i])*(-np.expm1(-h/far))+slope[i]*(h+far*np.expm1(-h/far))
    paths = [(d,w) for x,w in receivers(data) for d in (x,2*length-x)]

    def at(s):
        dt_s = s*dt
        wave = y[:-1]+slope*dt_s
        lagged = wave-far*slope+(z[:-1]-y[:-1]+far*slope)*np.exp(-dt_s/far)
        signal = (near/far)*wave+(1-near/far)*lagged
        ages = t[-2:,None]-t[:-1]-dt_s
        valid = ages>0
        age = np.where(valid,ages,1.)
        kernel = sum(w*d*np.exp(-d*d/(4*alpha*age)-gamma*age)
                     for d,w in paths)/np.sqrt(4*np.pi*alpha*age**3)
        return np.where(valid,kernel,0.)@(dt*signal)

    values,error = quad_vec(at,0.,1.,epsabs=1e-13,epsrel=1e-12)
    return float(values[1]-values[0]),float(2*error)


def candidate(data,near,far,jitter,sign):
    keys = ("times_s","near_K","ambient_K","near_width_m","length_m","loss_per_s",
            "diffusivity_m2_s","clock_Hz","tip_pairs")
    c = data["contrasts"][-1]
    params = dict(kind="fin_pair",near_lag_s=near,far_lag_s=far,knot_weights=[c],
                  timing_derivatives=True,far_width_m=data["near_width_m"],
                  **{k:data[k] for k in keys})
    grad = np.zeros(len(c))
    for x,w in receivers(data):
        r = solve(dict(params,position_m=x))
        grad += w*np.array(r["time_sensitivities_K_s"][0])
    shift = jitter*sign*np.sign(grad)
    t = np.array(data["times_s"])+shift-shift[0]
    if not np.all(np.diff(t)>0):
        raise ValueError("jitter loses strict time ordering")
    sensitivity = np.zeros(len(c))
    for x,w in receivers(data):
        r = solve(dict(params,position_m=x,times_s=t.tolist(),clock_Hz=None,timing_derivatives=False))
        sensitivity += w*np.array(r["knot_sensitivities"][0])
    sensitivity[0] -= sensitivity.sum()
    # Stay strictly within nearest-rounding cells.
    errors = (.4999*data["quantum_K"])*sign*np.sign(sensitivity)
    y = np.array(data["near_K"])+(errors-errors[0])
    replay = dict(data,near_lag_s=near,far_lag_s=far,times_s=t.tolist(),clock_Hz=None,
                  near_K=y.tolist(),subtract_initial=False,quantum_K=0.)
    row = solve(replay)["contrasts"][-1]
    value,estimate = direct(data,near,far,t,y-data["ambient_K"])
    bounds = [row[k]["value_K"] for k in ("lower","upper")]
    return dict(near_lag_s=near,far_lag_s=far,range_K=bounds,quadrature_K=value,
                quadrature_estimate_K=estimate,shift_s=shift.tolist(),rounding_K=errors.tolist())


def compare(data,jitter):
    if not 0<=jitter<.1:
        raise ValueError("use jitter below half a nominal gap")
    results = []
    for near,far,sign in ((.8,1.2,1),(1.2,.8,-1)):
        choices = [candidate(data,near+x,far+y,jitter,sign)
                   for x,y in itertools.product([-.01,.01],repeat=2)]
        # Compare the inward endpoints, allowing for omitted images.
        results.append(max(choices,key=lambda r:sign*r["range_K"][0 if sign>0 else 1]))
    a,b = results
    nominal = []
    for r in results:
        at_centre = solve(dict(data,near_lag_s=r["near_lag_s"],far_lag_s=r["far_lag_s"],
                               quantum_K=0.,subtract_initial=False))
        row = at_centre["contrasts"][-1]
        nominal.append([row[k]["value_K"] for k in ("lower","upper")])
    gap = nominal[1][0]-nominal[0][1]
    reversed_gap = a["range_K"][0]-b["range_K"][1]
    return dict(candidates=results,nominal_K=nominal,initial_margin_K=gap,
                reversal_margin_K=reversed_gap,bracketed=gap>0 and reversed_gap>0)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files",type=Path,nargs=2)
    p.add_argument("--jitter-us",type=float,required=True)
    args = p.parse_args()
    for run in ideal_timer(records(*args.files)):
        data = case(tuple(x[:102] for x in run),100,101)
        print(json.dumps(compare(data,args.jitter_us*1e-6),allow_nan=False),flush=True)
