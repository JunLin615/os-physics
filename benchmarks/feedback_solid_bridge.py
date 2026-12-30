"""Track prism candidates through a blend of coarse and fine heat operators."""
import argparse
import json

import numpy as np
from scipy.optimize import root

from .feedback_solid import absorb
from .feedback_solid_parity import check, full_kernel


def track(coarse, fine, temperature, watts, steps=80, ds=.05):
    """Pseudo-arclength with fixed inversion-odd projection, free power and blend."""
    n = len(temperature)
    if type(steps) is not int or steps < 1 or not 0 < ds < 1 or not 0 < watts < np.inf:
        raise ValueError("positive steps, power and arc step below one required")
    d = np.asarray(temperature).ravel()-300.
    v = (d-d[::-1])/2
    if np.linalg.norm(v) == 0:
        raise ValueError("an inversion-asymmetric seed is required")
    v /= v @ v
    # Scale temperature by the number of cells across the square so
    # a unit change in RMS temperature contributes one to the arc.
    x = np.r_[d/n, watts, 0.]
    zero = np.zeros(len(d))
    ones = np.ones(len(d))

    def system(x, jac=False):
        d, power, t = x[:-2]*n, x[-2], x[-1]
        G = coarse+t*(fine-coarse)
        q = absorb(ones, zero, 300.+d)
        if not jac:
            return np.r_[d-power*(G @ q), v @ d-1.]
        h = .0001
        deriv = (absorb(ones, zero, 300.+d+h)-absorb(ones, zero, 300.+d-h))/(2*h)
        return np.vstack([np.column_stack([n*(np.eye(len(d))-power*G*deriv),
                                           -G @ q, -power*((fine-coarse) @ q)]),
                          np.r_[n*v, 0., 0.]])

    axis = np.zeros_like(x)
    axis[-1] = 1.
    previous = axis
    rows = []
    out = dict(trace=rows)
    try:
        for _ in range(steps):
            tangent = np.linalg.solve(np.vstack([system(x, True), previous]), axis)
            tangent /= np.linalg.norm(tangent)
            delta = (x[:-2]*n).reshape(n, n)
            row = dict(blend=float(x[-1]), mean_K=float(300.+delta.mean()), incident_W=float(x[-2]),
                       inversion_K=float(abs(delta-delta[::-1, ::-1]).max()),
                       diagonal_K=float(abs(delta-delta[::-1, ::-1].T).max()),
                       residual=float(abs(system(x)).max()), blend_rate=float(tangent[-1]))
            rows.append(row)
            if row["diagonal_K"] > 1e-7 or row["residual"] > 1e-7 or x[-2] <= 0:
                raise RuntimeError("check diagonal reflection, residual or power")
            if x[-1] == 1.:
                return dict(out, temperature_K=(300.+delta).tolist())
            if len(rows) > 1 and x[-1] == 0.:
                raise RuntimeError("returned through the coarse boundary")
            trial = x+ds*tangent
            fixed = not 0. < trial[-1] < 1.
            normal = axis if fixed else tangent
            if fixed:
                trial[-1] = np.clip(trial[-1], 0., 1.)
            fit = root(lambda u: np.r_[system(u), normal @ (u-trial)], trial,
                       jac=lambda u: np.vstack([system(u, True), normal]), tol=1e-10)
            if not fit.success or abs(fit.fun).max() > 1e-7:
                raise RuntimeError(fit.message)
            if np.linalg.norm(fit.x-trial) > ds:
                raise RuntimeError("large correction")
            x, previous = fit.x, tangent
            if fixed:
                x[-1] = trial[-1]
            elif not 0 <= x[-1] <= 1:
                raise RuntimeError("corrector left the blend interval")
    except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
        return dict(out, unresolved=str(exc))
    return dict(out, unresolved="step budget")


def compare(m=4, modes=128, steps=80, ds=.05):
    if type(m) is not int or m < 2 or m % 2:
        raise ValueError("nested even radial counts required")
    source = check(2, modes, np.arange(1., 24., .25).tolist())
    lift = np.kron(np.eye(4), np.ones((m//2, 1)))
    P = np.kron(lift, lift)
    coarse = P @ full_kernel(2, modes) @ P.T/(m//2)**2
    fine = full_kernel(m, modes)
    trials = []
    for item in source["rows"]:
        for member in item.get("pair", []):
            row = dict(source_K=item["mean_K"], amplitude_K=member["amplitude_K"])
            trials.append(row)
            if "unresolved" in member:
                row.update(unresolved=member["unresolved"])
                continue
            start = lift @ member["temperature_K"] @ lift.T
            row.update(track(coarse, fine, start, member["incident_W"], steps, ds))
    return dict(m=m, modes=modes, steps=steps, ds=ds, source=source, trials=trials)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m", type=int, default=4)
    parser.add_argument("--modes", type=int, default=128)
    parser.add_argument("--steps", type=int, default=80)
    parser.add_argument("--ds", type=float, default=.05)
    print(json.dumps(compare(**vars(parser.parse_args())), allow_nan=False))
