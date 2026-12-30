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


def run(n, steps, gain_N_K=2., *, return_stroke=False, limit_N=30., width_m=0., order=None, clipped=False,
        sensor=None):
    """Fixed speed .08 m/s. Track local load roots on [0, limit_N]."""
    if (any(type(v) is not int or v < 1 for v in (n, steps))
            or not np.isfinite(gain_N_K) or not 0 < limit_N < np.inf):
        raise ValueError("positive mesh, steps, load limit and finite gain required")
    if clipped and (order is not None or width_m == 0.):
        raise ValueError("clipping requires a finite footprint without tensor order")
    if order is None:
        order = 3 if width_m else 1
    if type(order) is not int or order < 1 or not 0. <= width_m <= .002:
        raise ValueError("positive quadrature order and square width in [0, 2 mm] required")
    xi, weights = np.polynomial.legendre.leggauss(order)
    offsets = np.array(np.meshgrid(xi, xi)).reshape(2, -1).T*width_m/2
    shares = np.outer(weights, weights).ravel()/4
    x, faces, cap, H = _plate(n)
    if sensor is not None:
        weights = np.asarray(sensor(x, faces), float)
        if (weights.shape != (len(x),) or not np.isfinite(weights).all()
                or abs(weights.sum()-1.) > 1e-11 or weights.min() < -1e-13):
            raise ValueError("normalized plate sensor weights required")
    dt = .1/steps
    path = np.column_stack((np.linspace(.001, .009, steps+1), np.full(steps+1, .0037)))
    if return_stroke:
        path = np.vstack((path, path[-2::-1]))
    old = np.zeros(len(cap))
    force = 10.
    work = missing = missed_G = 0.
    record = dict(n=n, steps=steps, gain_N_K=gain_N_K, limit_N=limit_N, return_stroke=return_stroke,
                  width_m=width_m, order=None if clipped else order, clipped=clipped, history=[])
    for left, right in zip(path, path[1:]):
        # Full kinetic slip, mu=.2, equal heat split, G/F=.001 W/(K N).
        if clipped:
            from .platen_clip import moments
            blocks = moments(x, faces, left, right, width_m, dt)

        def unit(values):
            A, B = np.zeros_like(H), np.zeros_like(H)
            source = np.zeros_like(cap)
            source[0] = .008*dt*values.sum()/2
            if clipped:
                a, b = np.tensordot(values, blocks, axes=1)
                source[1:] = -.008*(a+b)[0, 1:]
                return .001*a, .001*b, source, 0., 0.
            lost = missed = 0.
            for offset, share in zip(offsets, shares):
                segment = np.array([left, right])+offset
                q = trace(x, faces, segment, .008*values*share, dt)
                a, b, gap = exchange(x, faces, segment, .001*values*share, dt)
                A += a.toarray()
                B += b.toarray()
                source[1:] += q["nodal_J"]
                lost += q["uncovered_J"]
                missed += gap
            return A, B, source, lost, missed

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
        if sensor is not None:
            record["history"][-1].update(sensor_K=float(weights @ new[1:]),
                                         step_K_s=float(dt/2*(weights @ (old[1:]+new[1:]))))
        old, force = new, load
    return record


if __name__ == "__main__":
    for n in (2, 4, 8):
        for k in (4, 8, 16):
            print(json.dumps(run(n, k), allow_nan=False))
