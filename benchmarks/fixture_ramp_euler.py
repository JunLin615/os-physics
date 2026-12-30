"""Estimate Euler truncation from a high-frequency bound for bulk damping."""
import argparse
import json
from math import exp, lgamma, log, pi

import numpy as np
from scipy.sparse.linalg import splu

from os_physics.solid_modes import _quadratic_mass
from .fixture_ramp_laplace import alias_scale, extrapolate, initial_problem, odd_tail


def scales(problem):
    mass, k, _, load, probe, duration = problem["args"]
    local = _quadratic_mass()
    roots = np.sqrt(local.diagonal())
    ratio = np.linalg.eigvalsh(local/roots[:, None]/roots)[0]
    support = abs(k-problem["bulk"])
    omega2 = np.max(np.asarray(support.sum(axis=1)).ravel()/mass.diagonal())/ratio
    solve = splu(mass.tocsc()).solve
    coefficient = np.sqrt((probe @ solve(probe))*(load @ solve(load)))/duration
    return dict(mass_ratio=ratio, support_per_s2=omega2, coefficient=coefficient)


def tail(t, n, shift, coefficient, support_per_s2, beta, radius=None):
    """Upper estimate for one primitive in nrad s/K, infinite minus finite Euler sum."""
    if radius is None:
        radius = n/(n+5)
    if not 0 < radius < 1 or not 0 < beta < np.inf or not 0 < t < np.inf or n < 1:
        raise ValueError("positive beta, time and order, radius fraction between zero and one")
    j = n+1
    y = (1-radius)*j*pi/t
    gap = 1-(support_per_s2+1/beta**2)/y**2
    if gap <= 0:
        raise ArithmeticError("support estimate reaches the integration disks")
    if coefficient == 0:
        return 0.
    value = exp(shift-log(t)+lgamma(n+1)-n*log(2*radius*j)
                +log(coefficient)-5*log(y)-log(gap)+log(1+j/(n+4)))
    if not np.isfinite(value) or value < np.finfo(float).tiny:
        raise ArithmeticError("tail estimate outside normal floating-point range")
    return value


def check(orders=(12, 16, 20, 28), shifts=(10., 12.), radius=None):
    if (not orders or any(type(n) is not int or n < 1 for n in orders)
            or not shifts or not all(0 < s < np.inf for s in shifts)):
        raise ValueError("positive Euler orders and finite positive shifts required")
    problem = initial_problem()
    if "unresolved" in problem:
        return problem
    data = scales(problem)
    a, b = problem["gate"]
    _, k, _, load, probe, duration = problem["args"]
    scale = alias_scale(k, load, probe, duration, (a, b))
    rows = []
    for n in orders:
        for shift in shifts:
            row = dict(order=n, shift=shift, alias_nrad_K=scale*odd_tail(shift, 1))
            try:
                values = [tail(t, n, shift, data["coefficient"], data["support_per_s2"],
                               1.02558e-6, radius) for t in (a, b)]
                row.update(euler_nrad_K=sum(values)/(b-a))
            except ArithmeticError as exc:
                row.update(unresolved=str(exc))
            rows.append(row)
    paired = []
    if len(shifts) == 2 and shifts[1] > shifts[0]:
        low, high = shifts
        alias = extrapolate(scale, low, high, 0., 0.)["remaining_alias_nrad_K"]
        ratio = np.exp(-2*(high-low))
        for left, right in zip(rows[::2], rows[1::2], strict=True):
            if "unresolved" not in left and "unresolved" not in right:
                error = (right["euler_nrad_K"]+ratio*left["euler_nrad_K"])/(-np.expm1(-2*(high-low)))
                paired.append(dict(order=left["order"], alias_nrad_K=alias, euler_nrad_K=error))
    return dict(scales=data, radius=radius, rows=rows, paired=paired)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--orders", type=int, nargs="+", default=[12, 16, 20, 28])
    p.add_argument("--shifts", type=float, nargs="+", default=[10., 12.])
    p.add_argument("--radius", type=float)
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
