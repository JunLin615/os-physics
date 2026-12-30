"""Resolve the mass-damping contrast at fixed bulk damping on a frozen fixture."""
import argparse
from functools import lru_cache
import json

import numpy as np
from scipy.linalg import eigh

from .fixture_ramp_laplace import initial_problem
from .panel_transform import invert


def modal_system(mass, stiffness, bulk, load, probe):
    """All modes of the supported fixture with the support correction in trace DOFs."""
    eigen, basis = eigh(stiffness.toarray(), mass.toarray())
    extra = stiffness-bulk
    rows, cols = extra.nonzero()
    idx = np.union1d(rows, cols)
    trace = basis[idx]
    correction = extra[idx][:, idx].toarray()
    return eigen, trace, correction, basis.T @ load, basis.T @ probe


def solve(eigen, trace, correction, rhs, s, alpha, beta):
    """Solve D x - s beta T.T H T x = rhs, returning modal amplitudes."""
    inverse = 1/(s*(s+alpha)+(1+s*beta)*eigen)
    base = inverse*rhs
    if not beta or not len(trace):
        return base
    lift = s*beta*inverse[:, None]*(trace.T @ correction)
    displacement = np.linalg.solve(np.eye(len(trace))-trace @ lift, trace @ base)
    return base+lift @ displacement


def contrast(system, duration, alpha, beta):
    """Integrated tilt change for a unit temperature ramp, in the Laplace domain."""
    eigen, trace, correction, load, probe = system

    @lru_cache(maxsize=512)
    def transform(s):
        x = solve(eigen, trace, correction, load, s, 0., beta)
        y = solve(eigen, trace, correction.T, probe, s, alpha, beta)
        # Transpose, not Hermitian adjoint. In this basis the mass is identity.
        return -alpha*(y @ x)/(duration*s**2)
    return transform


def scan(system, duration, gate, alpha, betas, orders, shift):
    start, end = gate
    for beta in betas:
        transform = contrast(system, duration, alpha, beta)
        rows = []
        for n in orders:
            left, right = (invert(transform, t, n, shift) for t in gate)
            mean = (right-left)/(end-start)
            rows.append(dict(order=n, mean_nrad_K=mean, linearized_nrad=.01*mean))
        yield dict(beta_s=beta, contour=rows)


def check(alpha=635.18, betas=(0., 5.e-9, 1.e-8, 2.e-8, 1.02558e-6),
          orders=(12, 24, 48), shift=12.):
    if (not betas or not orders or any(type(n) is not int or n < 1 for n in orders)
            or not all(0 <= x < np.inf for x in (alpha, *betas)) or not 0 < shift < np.inf):
        raise ValueError("nonnegative damping, positive orders and contour shift required")
    problem = initial_problem()
    if "unresolved" in problem:
        return problem
    mass, k, _, load, probe, duration = problem["args"]
    system = modal_system(mass, k, problem["bulk"], load, probe)
    gate = problem["gate"]
    return dict(alpha_per_s=alpha, shift=shift, duration_s=duration, gate_s=gate,
                modes=len(system[0]), trace_dofs=len(system[1]), rise_K=.01,
                cases=list(scan(system, duration, gate, alpha, betas, orders, shift)))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--alpha", type=float, default=635.18)
    p.add_argument("--betas", type=float, nargs="+", default=[0., 5.e-9, 1.e-8, 2.e-8, 1.02558e-6])
    p.add_argument("--orders", type=int, nargs="+", default=[12, 24, 48])
    p.add_argument("--shift", type=float, default=12.)
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
