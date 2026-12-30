"""Independent one-mode reference for the common delay and patch sensitivity fit."""
import argparse
import json

import numpy as np
from mpmath.ctx_iv import MPIntervalContext

from os_physics.project import run
from .base_probe_calibration import calibrated


def response(ctx, shift, tau=None):
    """Return three residual slopes per unit shape value, offsets, and delay derivatives in µm."""
    if tau is None:
        tau = ctx.mpf(1)/10000
    w = ctx.sqrt(12000)
    steps = [(0, ctx.mpf(1000)/7), (7, -ctx.mpf(20000)/91), (20, ctx.mpf(1000)/13)]

    def edge(ms):
        t = ctx.mpf(ms)/1000+shift
        total, derivative = 0, 0
        for start, slope in steps:
            if ms < start:
                continue
            age = t-ctx.mpf(start)/1000
            decay = ctx.exp(-age/tau)
            sine, cosine = ctx.sin(w*age), ctx.cos(w*age)
            factor = -ctx.mpf(2500000)*slope/12000
            lag = 1+(w*tau)**2
            # Collect powers of lag before interval evaluation. Otherwise
            # subtracting two O(tau*t) terms defeats broad lag intervals.
            zero = age**2/2-(1-cosine)/12000
            first = age-sine/w
            total += factor*(zero-tau*first+12000*tau**2*(
                age**2/2-tau*age+tau**2*(1-decay)))/lag
            derivative += factor*(first+tau*(cosine-1)+12000*tau**2*(
                age-tau*(1-decay)))/lag
        memory = ctx.exp(-t/tau)/10
        return total, -tau*memory, derivative, memory

    edges = [2, 9, 30, 40]
    area = [edge(ms) for ms in edges]
    measured = [-ctx.mpf(237)/70, -ctx.mpf(9359)/210, -25]
    results = []
    for j, target in enumerate(measured):
        row = [(b-a)*1000/(edges[j+1]-edges[j]) for a, b in zip(area[j], area[j+1], strict=True)]
        row[1] -= target
        results.append(row)
    return results


def determinant(rows):
    (a, b, c, d), (e, f, g, h) = rows[:2]
    return a*f-e*b, c*f+a*h-g*b-e*d


def bracket(ctx, divisions):
    """Check strict monotonicity across the entire allowed delay interval."""
    if type(divisions) is not int or divisions < 1:
        raise ValueError("positive number of intervals required")
    x = ctx.mpf(1)/1000
    left, right = -x, x
    lo = determinant(response(ctx, left))[0]
    hi = determinant(response(ctx, right))[0]
    if not ((lo < 0 and hi > 0) or (hi < 0 and lo > 0)):
        raise ArithmeticError("endpoint signs unresolved")
    sign = 1 if hi > 0 else -1
    lower = np.inf
    for j in range(divisions):
        cell = x*(ctx.mpf([2*j, 2*j+2])/divisions-1)
        derivative = determinant(response(ctx, cell))[1]
        lower = min(lower, float((sign*derivative).a))
    for _ in range(40):
        mid = (left+right)/2
        value = sign*determinant(response(ctx, mid))[0]
        if value.a > 0:
            right = mid
        elif value.b < 0:
            left = mid
        else:
            break
    return left+(right-left)*ctx.mpf([0, 1]), lower


def example(delay, fraction, row):
    data = calibrated()
    spec = data["relative_probes"]["side"]
    spec["windows_s"].append([.03, .04])
    spec["windows_s"] = (np.array(spec["windows_s"])+delay).tolist()
    del spec["log"]
    values = np.zeros((3, 2))
    values[row] = [1-fraction, fraction]
    spec["response_uv"]["values"] = values.tolist()
    return data


def study(divisions=32, check=False):
    ctx = MPIntervalContext()
    ctx.dps = 40
    shift, lower = bracket(ctx, divisions)
    rows = response(ctx, shift)
    gain = -rows[0][1]/rows[0][0]
    weight = (gain-ctx.mpf(7)/30)*ctx.mpf(15)/2
    if not (weight > 0 and weight < 1):
        raise ArithmeticError("not a feasible fraction")
    third = rows[2][0]*gain+rows[2][1]

    def interval(x):
        return [float(np.nextafter(float(x.a), -np.inf)), float(np.nextafter(float(x.b), np.inf))]

    result = dict(divisions=divisions, unique=bool(lower > 0),
                  slope_lower_um2_s=float(np.nextafter(lower, -np.inf)),
                  delay_s=interval(shift), mean_shape=interval(gain),
                  upper_knot_fraction=interval(weight), third_residual_um=interval(third))
    if check:
        residuals = []
        for row in (0, 2):
            case = example(float(shift.mid), float(weight.mid), row)
            candidate, = run(case, "base_history")["relative_probes"]["side"]["candidates"]
            residuals.append((np.array(candidate["predicted_m"])*1.e6+[237/70, 9359/210, 25]).tolist())
        result["native_residuals_um"] = residuals
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=32)
    parser.add_argument("--check", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
