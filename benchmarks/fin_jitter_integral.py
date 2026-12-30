"""Independent Gauss and image allowances for the jitter sign witnesses."""

import argparse
import json
from math import erfc, exp, expm1, fsum, pi, sqrt
from pathlib import Path

import numpy as np

from .fin_jitter_witness import receivers
from .fin_quantum import case, ideal_timer, records


def _integral(t,y,n,f,data,rule):
    """Integrate a filtered polygon and explicit spatial densities at the final knot."""
    alpha,gamma = data["diffusivity_m2_s"],data["loss_per_s"]
    length = data["length_m"]
    nodes,weights = rule
    q = n/f
    step = np.diff(t)
    slope = np.diff(y)/step
    z = np.zeros_like(y)
    for i,h in enumerate(step):
        z[i+1] = y[i+1]-f*slope[i]+(z[i]-y[i]+f*slope[i])*exp(-h/f)
    sites = list(receivers(data))
    paths = [(d,w) for x,w in sites for d in (x,2*length-x)]
    cutoff = .001
    amplitude = (q+abs(1-q))*max(abs(y))
    initial = amplitude*fsum(w*erfc(d/(2*sqrt(alpha*cutoff))) for d,w in paths)
    # For each site, the omitted image series is a single delay of the
    # complete positive point transfer, with delay length 2L.
    delayed = amplitude*erfc(length/sqrt(alpha*t[-1]))
    terms,budget = [],[]
    for i,h in enumerate(step):
        upper = t[-1]-t[i]
        start = max(cutoff,t[-1]-t[i+1])
        if upper<=start:
            continue
        # Split to half-width <= 1/3 the analytic radius.
        stack = [(start,upper)]
        while stack:
            a,b = stack.pop()
            c,r = (a+b)/2,(b-a)/2
            radius = min(c/2,f)
            if r>radius/3:
                stack.extend([(a,c),(c,b)])
                continue
            distance = c-radius
            density = fsum(w*d*exp(-d*d/(4*alpha*(c+radius))-gamma*distance)
                           for d,w in paths)/sqrt(4*pi*alpha*distance**3)
            transient = (1-q)*(z[i]-y[i]+f*slope[i])
            constant = y[i]-(1-q)*f*slope[i]
            age = upper-c
            centre = constant+age*slope[i]+transient*exp(-age/f)
            magnitude = (abs(centre)+radius*abs(slope[i])
                         +abs(transient)*exp(-age/f)*expm1(radius/f))
            ratio = r/radius
            budget.append(4*r*density*magnitude*ratio**(2*len(nodes))/(1-ratio))
            ages = c+r*nodes
            series = sum(w*d*np.exp(-d*d/(4*alpha*ages)-gamma*ages)
                         for d,w in paths)/np.sqrt(4*pi*alpha*ages**3)
            x = upper-ages
            signal = constant+x*slope[i]+transient*np.exp(-x/f)
            terms.append(r*float(weights@(series*signal)))
    return fsum(terms),float(fsum(budget)+initial+delayed+1e-290*amplitude)


def replay(data,witness,jitter,order):
    if type(order) is not int or order<1 or not 0<=jitter<.1:
        raise ValueError("give positive order and nonnegative jitter below half a gap")
    rule = np.polynomial.legendre.leggauss(order)
    samples = []
    if len(witness["candidates"])!=2:
        raise ValueError("expected two candidates")
    for row,(a,b) in zip(witness["candidates"],[(.8,1.2),(1.2,.8)]):
        n,f = row["near_lag_s"],row["far_lag_s"]
        if not a-.01<=n<=a+.01 or not b-.01<=f<=b+.01:
            raise ValueError("outside lag box")
        shift,errors = np.asarray(row["shift_s"]),np.asarray(row["rounding_K"])
        if (shift.shape!=errors.shape or shift.shape!=(len(data["times_s"]),)
                or not np.all(abs(shift)<=jitter)
                or not np.all(abs(errors)<data["quantum_K"]/2)):
            raise ValueError("outside clock or rounding limits")
        for scale in [0,1]:
            t = np.asarray(data["times_s"])+scale*(shift-shift[0])
            y = np.asarray(data["near_K"])-data["ambient_K"]+scale*(errors-errors[0])
            if not np.all(np.diff(t)>0):
                raise ValueError("clock reverses")
            x,r = _integral(t,y,n,f,data,rule)
            u,v = _integral(t[:-1],y[:-1],n,f,data,rule)
            samples.append((x-u,r+v))
    def margin(i,j):
        return samples[i][0]-samples[j][0]-samples[i][1]-samples[j][1]
    before,after = margin(2,0),margin(1,3)
    return dict(order=order,initial_K=before,reversed_K=after,bracketed=min(before,after)>0,
                max_radius_K=float(max(r for x,r in samples)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files",type=Path,nargs=2)
    parser.add_argument("witness",type=Path)
    parser.add_argument("--jitter-us",type=float,required=True)
    parser.add_argument("--order",type=int,required=True)
    args = parser.parse_args()
    runs = ideal_timer(records(*args.files))
    candidates = list(map(json.loads,args.witness.read_text().splitlines()))
    for run,row in zip(runs,candidates,strict=True):
        data = case(tuple(x[:102] for x in run),100,101)
        print(json.dumps(replay(data,row,args.jitter_us*1e-6,args.order),allow_nan=False))
