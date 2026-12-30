"""Separate time integration, displacement interpolation and lag in Ritz exposures."""
import argparse
import json

import numpy as np
from scipy.linalg import expm

from .base_probe_dual import affine_lag, study as dual
from .base_probe_ritz import problem
from .base_probe_ritz_clock import ticks
from .base_sync import _propagate


def sampled(p, steps, tau):
    meta, square, read, force, times, decay, _ = problem(p, (.07, .09, .05, .07), (0., 0.))
    windows = np.array(meta["windows_s"])
    integrated = _propagate(square, read, force, times, windows.ravel(), decay, tau,
                            False, integrate=True)
    reference = (np.diff(integrated.reshape(windows.shape))/np.diff(windows))[:, 0]
    h = .001/steps
    knots = ticks(times, h)
    A = np.zeros((len(square), 4, 4))
    A[:, 0, 1] = A[:, 1, 2] = A[:, 2, 3] = 1.
    A[:, 1, 0], A[:, 1, 1] = -square, -decay
    step = expm(h*A)
    lag_map = affine_lag(h, tau)
    state = np.zeros((len(square), 4))
    lag = last = 0.
    spans = ticks(windows, h)
    area = np.zeros(spans.max()+1)
    for i, (start, end) in enumerate(zip(knots, knots[1:])):
        if start >= len(area)-1:
            break
        state[:, 2] = force[i]
        state[:, 3] = (force[i+1]-force[i])/(times[i+1]-times[i])
        for k in range(start+1, min(end+1, len(area))):
            state = np.einsum("ijk,ik->ij", step, state)
            current = read @ state[:, 0]
            lag, mean = lag_map @ [last, current-last, lag]
            area[k] = area[k-1]+h*mean
            last = current
    return reference, (np.diff(area[spans])/np.diff(windows))[:, 0]


def study(p=2, enriched=3, steps=4, tau=.005):
    row = dual(p, enriched, steps, tau)

    def split(degree, key):
        reference, linear = sampled(degree, steps, tau)
        midpoint = np.array(row[key+"_m"])
        lag = -np.array(row[key+"_lag_shift_m"])
        return dict(reference_m=reference.tolist(), interpolation_m=(linear-reference).tolist(),
                    motion_m=(midpoint-lag-linear).tolist(), lag_m=lag.tolist(),
                    total_m=(midpoint-reference).tolist())

    trial = split(p, "trial")
    high = split(enriched, "enriched")
    return dict(p=p, enriched=enriched, steps_per_ms=steps, tau_s=tau, trial=trial, fine=high,
                fine_minus_trial={k: np.subtract(high[k], trial[k]).tolist() for k in trial})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name, default in (("p", 2), ("enriched", 3), ("steps", 4), ("tau", .005)):
        parser.add_argument("--"+name, type=type(default), default=default)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
