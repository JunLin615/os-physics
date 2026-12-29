"""Enclose the indicated difference for the synthetic constant acceleration test."""
import argparse
import json
import math

import numpy as np

from os_physics.solid_gauges import base_gauges
from .base_gauges import request


def exact(times_s, tau_s, omega_squared=12000.):
    """Analytic strain after a one-pole filter from rest."""
    t = np.asarray(times_s, float)
    if not 0 <= tau_s < math.inf or not np.all(np.isfinite(t) & (t >= 0)):
        raise ValueError("need finite nonnegative sample times and time constant")
    if not 0 < omega_squared < math.inf:
        raise ValueError("need positive finite squared frequency")
    w = math.sqrt(omega_squared)
    r = w*tau_s
    transient = r*r*np.exp(-t/tau_s) if tau_s else 0.
    return -2.5/w**2*(1-(np.cos(w*t)+r*np.sin(w*t)+transient)/(1+r*r))


def difference_gain(reference, sensor, tau, sensor_tau=None):
    """L1 distance of two mean causal filter kernels, truncated at time zero."""
    a, b = (np.asarray(grid, float) for grid in (reference, sensor))
    ta, tb = tau, tau if sensor_tau is None else sensor_tau
    if not all(0 < t < math.inf for t in (ta, tb)) or any(
            t.ndim != 1 or not t.size or not np.all(np.isfinite(t) & (t >= 0))
            for t in (a, b)):
        raise ValueError("need positive lags and two nonempty nonnegative time vectors")
    knots = np.union1d(0., np.union1d(a, b))
    gain = 0.
    for start, end in zip(knots, knots[1:]):
        # Look backwards from end. Each kernel is c/lag * exp(-x/lag).
        def coefficient(grid, lag):
            return np.exp((end-grid[grid >= end])/lag).sum()/len(grid)
        ca, cb = coefficient(a, ta), coefficient(b, tb)
        cuts = [0., end-start]
        if ca and cb and ta != tb:
            log_ratio = math.log(ca)-math.log(ta)-math.log(cb)+math.log(tb)
            cross = log_ratio*min(ta, tb)*(max(ta, tb)/(tb-ta))
            if 0 < cross < cuts[-1]:
                cuts.insert(1, cross)
        for lo, hi in zip(cuts, cuts[1:]):
            def mass(c, lag):
                return c*math.exp(-lo/lag)*(-math.expm1((lo-hi)/lag))
            gain += abs(mass(cb, tb)-mass(ca, ta))
    return float(gain)


def audit(steps, limit=4e-6):
    if not 0 < limit < math.inf:
        raise ValueError("need positive finite absolute strain threshold")
    case = request(steps)
    out = base_gauges(**case)
    sampled = out["pairs"]["axial"]["sampled"]
    estimate = sampled["indicated_strain"]
    truth, bounds = {}, {}
    # |strain''| <= 2.5/s². The filter kernel is positive, and the
    # interpolation error starts at zero. Its weighted mass to t is 1-exp(-t/tau).
    error = 2.5*max(np.diff(case["times_s"]))**2/8
    for name, gauge in case["gauges"].items():
        t = np.asarray(gauge["sample_times_s"])
        tau = gauge["readout"]["tau_s"]
        truth[name] = float(exact(t, tau).mean())
        bounds[name] = float(error*np.mean(-np.expm1(-t/tau)))
    a, b = (case["gauges"][name] for name in ("xz", "yz"))
    if a["readout"]["tau_s"] != b["readout"]["tau_s"]:
        raise ValueError("difference bound requires equal lags")
    radius = error*difference_gain(a["sample_times_s"], b["sample_times_s"], a["readout"]["tau_s"])
    reference = truth["yz"]-truth["xz"]
    decision = "unresolved"
    if abs(estimate)+radius <= limit:
        decision = "within"
    elif abs(estimate)-radius > limit:
        decision = "exceeds"
    return dict(steps=steps, estimate=estimate, reference=reference,
                error=estimate-reference, interpolation_bound=radius, separate_bound=sum(bounds.values()),
                limit=limit, decision=decision)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, nargs="+", default=[16,32,64,128,256])
    parser.add_argument("--limit", type=float, default=4e-6)
    options = parser.parse_args()
    for count in options.steps:
        print(json.dumps(audit(count, options.limit), allow_nan=False))
