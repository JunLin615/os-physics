"""Can a second loaded thermometer discriminate two fixed coupon fits?"""
import json

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import solve


def readings(capacity, contact, lead, auxiliary=.3, link=.12, coast=4.):
    """10 s heating and selectable coast. Return primary and auxiliary in K."""
    model = dict(kind="thermal", capacity_J_K=[2., capacity, auxiliary],
                 links=[[0, 1, contact], [0, 2, link]], convection=[[1, lead, 300.]],
                 initial_K=[300.]*3, power_W=[0.]*3, times_s=[0., 10., 10.+coast],
                 extra_power_W=[[2.6, 0., 0.], [0.]*3], integrator="exponential")
    return np.array(solve(model)["history_K"])[1:, 1:]


def reference(auxiliary=.3, link=.12, coast=4.):
    """Independent temperature ODE, integrating rises above the common bath."""
    state = np.zeros(3)
    rows = []
    for watts, seconds in ((2.6, 10.), (0., coast)):
        def rhs(t, y):
            primary = .2*(y[0]-y[1])
            extra = link*(y[0]-y[2])
            return [(watts-primary-extra)/2, (primary-.01*y[1])/.4, extra/auxiliary]

        run = solve_ivp(rhs, (0., seconds), state, method="DOP853", atol=1e-12, rtol=1e-12)
        if not run.success:
            raise RuntimeError(run.message)
        state = run.y[:, -1]
        rows.append(state[1:]+300.)
    return np.array(rows)


def compare(auxiliary=.3, link=.12, bias=.25, sigma=.02):
    """Profile one unknown constant shared by both channels and sample times."""
    if not np.isfinite([bias, sigma]).all() or sigma <= 0:
        raise ValueError("finite bias and positive independent noise required")
    if not np.isfinite([auxiliary, link]).all() or auxiliary <= 0 or link <= 0:
        raise ValueError("positive finite capacity and link required")
    truth = reference(auxiliary, link)
    observed = truth+bias
    rows = []
    for capacity, contact in ((.4, .2), (.1, .05)):
        predicted = readings(capacity, contact, .01, auxiliary, link)
        delta = observed-predicted
        offset = delta.mean()
        rows.append(dict(capacity_J_K=capacity, contact_W_K=contact,
                         predicted_K=predicted.tolist(), offset_K=float(offset),
                         raw_chi2=float(np.sum((delta/sigma)**2)),
                         profiled_chi2=float(np.sum(((delta-offset)/sigma)**2)),
                         simultaneous_chi2=float(np.sum(np.diff(delta, axis=1)**2)/(2*sigma**2))))
    return dict(auxiliary_J_K=auxiliary, link_W_K=link, bias_K=bias, sigma_K=sigma,
                independent_K=truth.tolist(), branches=rows)


if __name__ == "__main__":
    for c in (.03, .3, 3.):
        print(json.dumps(compare(c)))
