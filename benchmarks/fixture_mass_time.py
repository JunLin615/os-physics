"""Refine Newmark in displacement increments using an initial tangent preconditioner."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import splu

from .fixture_dynamic import exposure
from .fixture_initial_ramp import prepare
from .fixture_mass_rk import model


def march(operators, acceleration, probe, duration, gate, steps, alpha, beta, tolerance, limit):
    """Implicit Newmark with evolving acceleration and a reused correction factor."""
    m, k, bulk = (operators[key] for key in ("mass", "stiffness", "bulk"))
    dt = duration/steps
    b, c = dt/2, (dt/2)**2
    solve = splu((m+b*(alpha*m+beta*bulk)+c*k).tocsc()).solve
    u, v, a = np.zeros((3, len(probe)))
    rows = [dict(time_s=0., tilt_nrad=0., tilt_rate_nrad_s=0.)]
    evaluations = 0
    peak = 0.
    for i in range(1, steps+1):
        trial, speed = u+dt*v+c*a, v+b*a
        for j in range(limit+1):
            u, v = trial+c*a, speed+b*a
            residual = m @ (acceleration(i/steps, u, v)-a)
            evaluations += 1
            error = float(np.max(abs(residual)))
            if not np.isfinite(error):
                raise ArithmeticError(f"nonfinite force at step {i}")
            if error <= tolerance:
                peak = max(peak, error)
                break
            if j == limit:
                raise ArithmeticError(f"step {i} unresolved after {j} corrections ({error} N)")
            a = a+solve(residual)
        rows.append(dict(time_s=i*dt, tilt_nrad=probe @ u, tilt_rate_nrad_s=probe @ v))
        if i*dt >= gate[1]:
            break
    return dict(evaluations=evaluations, peak_residual_N=peak, prefix_steps=i,
                exposure=exposure(rows, *gate))


def check(steps=(128, 256, 512), beta=1.8e-8, tolerance=1.e-15, limit=8, frozen=False):
    if (not steps or any(type(n) is not int or n < 1 for n in steps)
            or not 0 <= beta < np.inf or not 0 < tolerance < np.inf
            or type(limit) is not int or limit < 1):
        raise ValueError("positive steps, tolerance and correction count, nonnegative beta required")
    run = prepare()
    if "unresolved" in run:
        return run
    operators = {}
    try:
        dynamics, probe, residual = model(run, operators=operators)
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), stage="initial")
    cases = []
    gate, duration = (5.e-7, 1.5e-6), 6.e-6
    for n in steps:
        row = dict(steps=n)
        cases.append(row)
        try:
            for name, alpha in (("baseline", 0.), ("damped", 635.18)):
                row[name] = march(operators, dynamics(alpha, beta, frozen), probe, duration,
                                  gate, n, alpha, beta, tolerance, limit)
            row["change_nrad"] = (row["damped"]["exposure"]["mean_nrad"]
                                  -row["baseline"]["exposure"]["mean_nrad"])
        except ArithmeticError as exc:
            row.update(unresolved=str(exc))
    return dict(gate_s=gate, duration_s=duration, frozen=frozen, initial_residual_N=residual,
                beta_s=beta, tolerance_N=tolerance, limit=limit, cases=cases)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--steps", type=int, nargs="+", default=[128, 256, 512])
    p.add_argument("--beta", type=float, default=1.8e-8)
    p.add_argument("--tolerance", type=float, default=1.e-15)
    p.add_argument("--limit", type=int, default=8)
    p.add_argument("--frozen", action="store_true")
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
