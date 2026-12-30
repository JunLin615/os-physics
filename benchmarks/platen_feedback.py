"""Fully sliding thermal point on an insulated, meshed thin square platen."""
import json

import numpy as np
from scipy.optimize import brentq

from os_physics.contact_track import trace, exchange


def _plate(n):
    # 1 mm thick, volumetric capacity 1 MJ/m³/K, conductivity 10 W/m/K.
    x = .01*np.indices((n+1, n+1)).reshape(2, -1).T/n
    faces = []
    for i in range(n):
        for j in range(n):
            a = i*(n+1)+j
            faces.extend([[a, a+n+1, a+n+2], [a, a+n+2, a+1]])
    cap = np.r_[.01, np.zeros(len(x))]
    H = np.zeros((len(cap), len(cap)))
    area = .5*(.01/n)**2
    for f in np.array(faces):
        grad = np.linalg.inv(np.column_stack((np.ones(3), x[f])))[1:]
        cap[f+1] += 1000*area/3
        H[np.ix_(f+1, f+1)] += .01*area*(grad.T @ grad)
    return x, faces, cap, H


def run(n, steps, gain_N_K=2., *, return_stroke=False, limit_N=30.):
    """Fixed speed .08 m/s. Track local load roots on [0, limit_N]."""
    if (any(type(v) is not int or v < 1 for v in (n, steps))
            or not np.isfinite(gain_N_K) or not 0 < limit_N < np.inf):
        raise ValueError("positive mesh, steps, load limit and finite gain required")
    x, faces, cap, H = _plate(n)
    dt = .1/steps
    path = np.column_stack((np.linspace(.001, .009, steps+1), np.full(steps+1, .0037)))
    if return_stroke:
        path = np.vstack((path, path[-2::-1]))
    old = np.zeros(len(cap))
    force = 10.
    work = missing = missed_G = 0.
    record = dict(n=n, steps=steps, gain_N_K=gain_N_K, limit_N=limit_N, return_stroke=return_stroke,
                  history=[])
    for left, right in zip(path, path[1:]):
        # Full kinetic slip, mu=.2, equal heat split, G/F=.001 W/(K N).
        def unit(values):
            q = trace(x, faces, [left, right], .008*values, dt)
            a, b, gap = exchange(x, faces, [left, right], .001*values, dt)
            source = np.r_[.008*dt*values.sum()/2, q["nodal_J"]]
            return a.toarray(), b.toarray(), source, q["uncovered_J"], gap

        a, b, q, m, g = unit(np.array([force, 0.]))
        da, db, dq, dm, dg = unit(np.array([0., 1.]))
        lhs = np.diag(cap)+dt/2*H+b
        rhs = cap*old-(dt/2*H+a) @ old+q

        def solve(load):
            return np.linalg.solve(lhs+load*db, rhs+load*(dq-da @ old))

        def residual(load):
            return load-10.-gain_N_K*solve(load)[0]

        if residual(0.) >= 0 or residual(limit_N) < 0:
            return dict(record, unresolved="open contact or no bracket", trial_N=[0., limit_N])
        load = brentq(residual, 0., limit_N)
        new = solve(load)
        work += .008*dt*(force+load)
        missing += m+load*dm
        missed_G += g+load*dg
        record["history"].append(dict(force_N=load, shoe_K=float(new[0]),
                                      peak_plate_K=float(new[1:].max()), min_plate_K=float(new[1:].min()),
                                      work_J=work, uncovered_J=missing, uncovered_J_K=missed_G,
                                      defect_J=float(work-missing-cap @ new),
                                      residual_N=float(residual(load))))
        old, force = new, load
    return record


if __name__ == "__main__":
    for n in (2, 4, 8):
        for k in (4, 8, 16):
            print(json.dumps(run(n, k), allow_nan=False))
