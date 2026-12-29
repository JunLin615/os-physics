"""Identify an angled bilateral pad despite an unknown common force zero."""
import json

import numpy as np

from os_physics import solve
from .pad_inference import case


def infer(force, motion, *, check_K=-6., fit_datum=False, reference_m=None, tare_N=None):
    """Rows are (temperature rise K, reading, independent sigma) in N or metres."""
    # z = true force intercept N, slope N/K, force zero N, expansion ppm/K.
    length, nx, axial, area = .02, .6, 3.5e8, 1e-4
    if type(fit_datum) is not bool or (reference_m is not None and not fit_datum):
        raise ValueError("motion reference requires fit_datum")
    size = 5 if fit_datum else 4
    basis = np.eye(size)
    data, rows = [], []
    for group, is_motion in ((force, False), (motion, True)):
        for t, value, sigma in group:
            if not np.isfinite([t,value,sigma]).all() or sigma <= 0:
                raise ValueError("finite rows and positive independent sigmas required")
            row = (np.array([nx/axial, t*nx/axial, 0., length*t*1e-6]) if is_motion
                   else np.array([1., t, 1., 0.]))
            if fit_datum:
                row = np.r_[row, 1e-9 if is_motion else 0.]
            rows.append(row/sigma)
            data.append(value/sigma)
    for anchor, idx, scale in ((reference_m, 4, 1e-9), (tare_N, 2, 1.)):
        if anchor is not None:
            value, sigma = anchor
            if not np.isfinite([value,sigma]).all() or sigma <= 0:
                raise ValueError("finite zero reading and positive independent sigma required")
            rows.append(basis[idx]*scale/sigma)
            data.append(value/sigma)
    if not rows or not np.isfinite(check_K):
        raise ValueError("provide observations and a finite check temperature rise")
    design = np.asarray(rows)
    z, _, rank, singular = np.linalg.lstsq(design, data, rcond=None)
    inverse = np.linalg.pinv(design, rcond=max(design.shape)*np.finfo(float).eps)
    null = basis-inverse @ design
    true = basis[0]+check_K*basis[1]
    indicated = true+basis[2]
    result = dict(rank=int(rank), singular=singular.tolist(), check_K=check_K,
                  chi_square=float(np.linalg.norm(design @ z-data)**2),
                  null_projection_N=dict(true=float(np.linalg.norm(true @ null)),
                                         indicated=float(np.linalg.norm(indicated @ null))))
    if rank < size:
        return dict(result, unresolved="insufficient independent observations")
    intercept, slope, zero, ppm = z[:4]
    if slope == 0:
        return dict(result, unresolved="zero load slope")
    c = -nx*length*1e-6*ppm/slope
    compliance = c-nx**2/axial
    if compliance <= 0:
        return dict(result, unresolved="nonpositive fitted pad compliance")
    dc = (-c*basis[1]-nx*length*1e-6*basis[3])/slope
    jac = np.vstack((intercept*dc+c*basis[0], -dc/(area*compliance**2),
                     basis[2], basis[3]*1e-6, true, indicated))
    values = dict(rest_m=intercept*c, stiffness_N_m3=1/(area*compliance),
                  zero_N=zero, alpha_per_K=ppm*1e-6, true_N=true @ z, indicated_N=indicated @ z)
    if fit_datum:
        values["datum_m"] = z[4]*1e-9
        jac = np.vstack((jac, basis[4]*1e-9))
    factor = jac @ inverse
    return dict(result, estimates=values, local_std=dict(zip(values, np.linalg.norm(factor, axis=1))),
                covariance=(factor @ factor.T).tolist(), covariance_order=list(values))


def synthetic(zero_N=12., datum_m=0.):
    force, motion = [], []
    for run, t in zip(case()["experiments"], (6.,10.,8.,-6.)):
        m = run["model"]
        m["structure"]["stops"][0].update(rest_m=-.4e-6, stiffness_N_m3=5e12)
        r = solve(m)["structure"]
        load = r["stop_resultants"][0]["normal_force_N"]
        if t < 0:
            check = load
        else:
            force.append((t,load+zero_N,1.))
            motion.append((t,r["displacement_m"][1][0]+datum_m,1e-9))
    return force, motion, check


def study(zero_N=12.):
    force, motion, check = synthetic(zero_N)
    for n in range(4):
        r = infer(force, motion[:n])
        yield dict(motion_samples=n, holdout_N=check, **r)


if __name__ == "__main__":
    for r in study():
        print(json.dumps(r, allow_nan=False))
