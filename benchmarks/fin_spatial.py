"""Independent spatial reconstruction of finite-rod responses on two used clocks."""
import argparse
import json
from pathlib import Path

import numpy as np

from os_physics import solve
from .fin_causal import C, M, RHO, records


def spectral_grid(t, a, length, d, alpha, gamma, modes):
    """Lift the linear boundary and its slope, leaving exponentially decaying tails."""
    d = np.atleast_1d(d)
    t, a = np.asarray(t, float), np.asarray(a, float)
    if (type(modes) is not int or modes < 1 or not np.all((d > 0) & (d < length))
            or d.ndim != 1 or t.ndim != 1 or a.shape != t.shape
            or not np.isfinite(a).all() or not np.isfinite(t).all()
            or not 0 < alpha < np.inf or not 0 < gamma < np.inf or len(t) < 2 or t[0] or not np.all(np.diff(t) > 0)):
        raise ValueError("check fin, modes and clock")
    mu = np.sqrt(gamma/alpha)
    steady = np.exp(-d*mu)*(1+np.exp(-2*(length-d)*mu))/(1+np.exp(-2*length*mu))
    delay = steady*(length*np.tanh(length*mu)-(length-d)*np.tanh((length-d)*mu))/(2*alpha*mu)
    q = np.pi*(np.arange(modes)+.5)/length
    rates = gamma+alpha*q*q
    weights = 2*alpha*q*np.sin(q*d[:, None])/(length*rates)
    state = np.full(modes, -a[0], dtype=float)
    terms = np.empty((len(t)-1, modes))
    previous = 0.
    variation = 0.
    for i, dt in enumerate(np.diff(t)):
        slope = (a[i+1]-a[i])/dt
        state += (slope-previous)/rates
        state *= np.exp(-dt*rates)
        terms[i] = state
        variation += abs(slope-previous)
        previous = slope
    # At least a full sample gap separates every forcing jump from the reading.
    z = modes+.5
    c = alpha*(np.pi/length)**2
    dt = min(np.diff(t))
    first = 2/(np.pi*z)*(abs(a[0])+variation/(gamma+c*z*z))
    radius = first*np.exp(-dt*(gamma+c*z*z))/(-np.expm1(-dt*c*(2*z+1)))
    result = np.zeros((len(d), len(t)))
    result[:, 1:] = (steady[:, None]*a[1:]-delay[:, None]*(np.diff(a)/np.diff(t))
                     +weights@terms.T)
    return result, float(radius)


def spectral(t, a, length, d, alpha, gamma, modes):
    result, radius = spectral_grid(t, a, length, d, alpha, gamma, modes)
    return result[0], radius


def compare(t, a, modes=256, pairs=4):
    alpha = 15/(RHO*C)
    gamma = alpha*M*M
    case = dict(kind="fin", times_s=t.tolist(), boundary_K=(300+a).tolist(), ambient_K=300.,
                initial_K=300., length_m=.143, position_m=.0078, diffusivity_m2_s=alpha,
                loss_per_s=gamma, image_pairs=pairs, clock_Hz=100)
    response = solve(case)
    ref, tail = spectral(t, np.array(case["boundary_K"])-300., .143, .0078, alpha, gamma, modes)
    error = abs(ref-response["boundary_rise_K"])
    index = np.argmax(error)
    return dict(count=len(t), modes=modes, pairs=pairs, max_change_K=float(error[index]),
                at_s=float(t[index]), series_tail_K=tail, image_tail_K=max(response["radius_K"]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    p.add_argument("--modes", type=int, default=256)
    p.add_argument("--pairs", type=int, default=4)
    args = p.parse_args()
    for t, a, _ in records(args.first, args.second):
        print(json.dumps(compare(t, a, args.modes, args.pairs), allow_nan=False))
