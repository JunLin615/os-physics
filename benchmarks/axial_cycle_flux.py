"""Continuum face convolution for the synthetic 6 s / 4 s / 5 s axial cycle."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from .shoe_axial_flux import kernels, SLOPE, AREA, CAPACITY, LENGTH, EXPANSION


def study(hz=64, images=3):
    if type(hz) is not int or hz < 1:
        raise ValueError("positive integer steps per second required")
    dt = 1/hz
    ticks = np.arange(15*hz+1)*dt
    m, f = kernels(ticks, images)
    old = (np.diff(f)-ticks[:-1]*np.diff(m))/dt
    new = np.diff(m)-old
    # Independent left/right flux values allow jumps at the two bath switches.
    left, right = np.empty(len(old)), np.empty(len(old))
    gamma = EXPANSION/CAPACITY
    scale = dt/(2*CAPACITY*LENGTH)
    mean = surface = 300.
    pressure = 0.
    crossings, readings = [], []
    for i in range(len(old)):
        bath = 320. if i < 6*hz or i >= 10*hz else 290.
        left[i] = (4000+.01*pressure)*(bath*math.exp(-gamma*pressure)-surface)
        base_face = 300.+old[:i+1]@left[:i+1][::-1]+new[1:i+1]@right[:i][::-1]
        base_mean = mean+scale*left[i]

        def flux(p):
            h = 4000+.01*p
            return h*(bath*math.exp(-gamma*p)-base_face)/(1+h*new[0])

        def defect(p):
            return (305+p/SLOPE)*math.exp(-gamma*p)-base_mean-scale*flux(p)

        pressure = 0. if defect(0.) >= 0 else brentq(defect, 0., 20*SLOPE)
        right[i] = flux(pressure)
        surface = base_face+new[0]*right[i]
        previous = mean
        mean = base_mean+scale*right[i]
        # Integrate the within-step flux polynomial. The threshold is
        # unchanged by the transformation when pressure vanishes.
        if (previous > 305) != (mean > 305):
            def gap(u):
                return previous-305+scale*u*(2*left[i]+u*(right[i]-left[i]))
            crossings.append(float(ticks[i]+dt*brentq(gap, 0., 1.)))
        if i+1 in (6*hz, 10*hz, 15*hz):
            readings.append(dict(time_s=ticks[i+1], compression_N=pressure*AREA,
                                 face_K=surface*math.exp(gamma*pressure),
                                 mean_K=mean*math.exp(gamma*pressure)))
    return dict(hz=hz, images=images, crossings_s=crossings, readings=readings)


def compare(cells):
    from os_physics import solve
    case = json.loads((Path(__file__).resolve().parents[1]/"examples"/"axial_cycle.json").read_text())
    rows = []
    for n in cells:
        for rtol, step in ((1e-8, None), (1e-10, .05)):
            r = solve(dict(case, cells=n, rtol=rtol, max_step_s=step))
            rows.append(dict(cells=n, rtol=rtol, max_step_s=step,
                             crossings_s=[s["time_s"] for s in r["crossings"]],
                             final_N=r["history"][-1]["compression_N"]))
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hz", type=int, default=64)
    p.add_argument("--images", type=int, default=3)
    p.add_argument("--cells", type=int, nargs="+")
    args = p.parse_args()
    result = study(args.hz, args.images)
    if args.cells:
        result["finite_volume"] = compare(args.cells)
    print(json.dumps(result, allow_nan=False))
