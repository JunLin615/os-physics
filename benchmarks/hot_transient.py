"""Continuous-time reference for a hot unilateral end shoe with two attracting states."""
import argparse
from math import exp, log, sqrt
import json

from os_physics import solve

if __package__:
    from .stop_bath import heating
else:
    from stop_bath import heating


def model(initial_rise, duration, steps, bracket=None):
    data = heating([0,1000] if bracket is None else bracket)
    part = data.pop("model")
    data["stop"] = data.pop("anchor")
    part["thermal"].update(stop_feedback=data,isothermal_groups=["right"],
                           capacity_J_m3K={"metal":1e6},
                           initial_K=dict(frame="bench",axes_m={"x":[0,.02]},
                                          values_K=[310,300+initial_rise]),
                           times_s=[duration*i/steps for i in range(steps+1)])
    return part


def exact(initial, time):
    # Single axial thermal cell. End rise y, capacity 1 J/K.
    # y' = .05(10-y) + .001 max(0, k(y-g))(30-y).
    g = 2.6/.12-10
    k = .12e-6/(1/5e8+.36/3.5e8)
    rate = .001*k
    b = 30+g-.05/rate
    c = 30*g-.5/rate
    split = sqrt(b*b-4*c)
    lower,upper = (b-split)/2,(b+split)/2
    onset = None
    if initial<=g:
        rise = 10+(initial-10)*exp(-.05*time)
    else:
        if initial<lower:
            onset = log((g-lower)*(initial-upper)/((g-upper)*(initial-lower)))/(rate*split)
        if onset is not None and time>=onset:
            rise = 10+(g-10)*exp(-.05*(time-onset))
        elif initial==lower:
            rise = lower
        else:
            ratio = (initial-upper)/(initial-lower)*exp(-rate*split*time)
            rise = (upper-ratio*lower)/(1-ratio)
    return dict(rise_K=rise,compression_N=k*max(0.,rise-g),opening_s=onset,
                unstable_rise_K=lower,hot_rise_K=upper)


def compare(initial,time,steps):
    target = exact(initial,time)
    result = solve(model(initial,time,steps))
    load = result["fields"]["intervals"][-1]["stop_feedback"]["compression_N"]
    return dict(initial_rise_K=initial,time_s=time,steps=steps,reference=target,
                predicted_N=load,error_N=load-target["compression_N"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",type=int,metavar="STEPS")
    parser.add_argument("--scan",action="store_true")
    parser.add_argument("--rise",type=float,default=12.)
    parser.add_argument("--duration",type=float,default=10.)
    args = parser.parse_args()
    if args.emit:
        case = model(args.rise,args.duration,args.emit)
        if args.scan:
            case["thermal"]["stop_feedback"]["interior_N"] = [1,100]
        print(json.dumps(case))
    else:
        for n in (1,8,16):
            print(json.dumps(compare(args.rise,args.duration,n)))
