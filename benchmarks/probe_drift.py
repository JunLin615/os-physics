"""Synthetic fit ambiguity with continuous primary parameters and drifting links."""
import json

import numpy as np
from scipy.integrate import solve_ivp

from os_physics.probe_bounds import probe_bounds
from os_physics.probe_coverage import evaluate, predict


def stages(contact, drift):
    return [dict(duration_s=t, power_W=p,
                 contact_W_K=contact*np.array([1-d, 1+d]),
                 lead_W_K=.01*np.array([1-2*d, 1+2*d]),
                 link_W_K=[.116, .124])
            for t, p, d in [(10., 2.6, .01), (4., 0., drift), (6., 0., drift)]]


def reference(drift):
    """Independent flux ODE with post-heating changes in contact and lead."""
    state = np.zeros(3)
    rows = []
    for seconds, watts, d in [(10., 2.6, .01), (4., 0., drift), (6., 0., drift)]:
        def flux(t, y):
            contact = .2*(1-d*np.sin(np.pi*t/seconds))
            lead = .01*(1+2*d*t/seconds)
            q = contact*(y[0]-y[1])
            b = .118*(y[0]-y[2])
            return [(watts-q-b)/2., (q-lead*y[1])/.398, b/2.95]
        run = solve_ivp(flux, (0., seconds), state, method="DOP853", rtol=1e-12, atol=1e-13)
        if not run.success:
            raise RuntimeError(run.message)
        state = run.y[:, -1]
        rows.append(300.+state)
    return np.array(rows)


def study(assumed, actual=.3, seed=1578, runs=4096, n=1):
    truth = reference(actual)
    rng = np.random.default_rng(seed)
    y = truth[:2, 1:]+np.array([[.25], [-.1]])+.02*rng.normal(size=(runs, 2, 2))
    z = truth[-1, 2]-truth[-1, 1]+.02*np.diff(rng.normal(size=(runs, 2)), axis=1).ravel()
    retained, hits, bounds = [], [], []
    for capacity, contact in ((.4, .2), (.1, .05)):
        keep = np.zeros(runs, bool)
        hit = np.zeros(runs, bool)
        widths = []
        for i, j in np.ndindex(n, n):
            a = 2.9 + .2*np.array([i, i+1])/n
            law = stages(contact, assumed)
            for stage in law:
                stage["link_W_K"] = .116 + .008*np.array([j, j+1])/n
            box = probe_bounds(capacity*np.array([.99, 1.01]), a, law)
            # Use only auxiliary minus primary. No reference in this study.
            lo = box[:, 0, 2]-box[:, 1, 1]
            hi = box[:, 1, 2]-box[:, 0, 1]
            widths.append(hi-lo)
            mid, radius = (hi+lo)/2, (hi-lo)/2
            pairs = np.column_stack([np.zeros(2), mid[:2]])
            result = predict(y, pairs[None], [mid[-1]], .02,
                             training_error_K=radius[:2]/2, future_error_K=radius[-1])
            keep |= result["retained"][:, 0]
            hit |= evaluate(result, z)["covered"]
        retained.append(keep)
        hits.append(hit)
        bounds.append(np.max(widths, axis=0).tolist())
    return dict(assumed=assumed, actual=actual, seed=seed, runs=runs,
                n=n, max_cell_width_K=bounds, retained=np.sum(retained, axis=1).tolist(),
                covered_by_branch=np.sum(hits, axis=1).tolist(),
                covered=int(np.any(hits, axis=0).sum()))


if __name__ == "__main__":
    for n in (1, 2, 4, 8):
        for d in (0., .30):
            print(json.dumps(study(d, n=n)))
