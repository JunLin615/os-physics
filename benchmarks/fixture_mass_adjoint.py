"""Pull a gated damping difference back to forces on the two evolving linear paths."""
import argparse
import json

import numpy as np
from numpy.polynomial import legendre
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import splu

from .fixture_initial_ramp import prepare
from .fixture_mass_rk import model
from .fixture_mass_tube import coefficients, controls


def backward(mass, stiffness, bulk, change, probe, duration, gate, alpha, beta, tolerance, observe):
    """Adjoint for baseline and physical difference in reverse elapsed time."""
    a, end = gate
    if (not 0 <= a < end <= duration < np.inf or not 0 < alpha < np.inf
            or not 0 <= beta < np.inf or not 1.e-13 <= tolerance < 1.):
        raise ValueError("ordered ramp gate, positive alpha, nonnegative beta and valid tolerance required")
    solve = splu(mass.tocsc()).solve
    k, bulk, dk = (.5*(op+op.T) for op in (stiffness, bulk, change))
    n = len(probe)
    source = solve(probe)
    scale = np.max(abs(source))
    if not 0 < scale < np.inf:
        raise ValueError("nonzero finite probe required")
    span = (end-a)/end
    source = source/(scale*span)
    factor = alpha*end
    # s = 1-t/end. Physical covectors are M A and end*M B.
    # Divide both by scale and the baseline pair by a further alpha*end.
    def operator(s, y, on):
        u, v, w, z = y.reshape(4, n, -1)
        x = end*(1.-s)/duration
        result = []
        for i, b in enumerate((v, z)):
            variable = x*(dk @ b)
            displacement = -end**2*(k @ b+variable)
            speed = -end*beta*(bulk @ b+variable)
            if i:
                if on:
                    displacement += mass @ source[:, None]
                speed += mass @ (w-factor*z)
            else:
                speed += mass @ (u-z)
            result.extend((displacement, speed))
        return np.vstack(result)

    nodes, weights = legendre.leggauss(9)
    basis = legendre.legvander(nodes, 7)
    transform = (np.arange(8)+.5)[:, None]*basis.T*weights
    diff = basis[:, :7] @ legendre.legder(np.eye(8))
    edges = legendre.legvander([-1., 1.], 7)
    initial = np.zeros(4*n)
    previous = np.zeros((4, n))
    multipliers = scale*np.array([factor, factor*end, 1., end])
    jumps = np.zeros(4)
    errors = np.zeros(4)
    count = 0
    for first, last, on in ((0., span, True), (span, 1., False)):
        if first == last:
            continue

        def rhs(s, y):
            return solve(operator(s, y, on).reshape(4, n).T).T.ravel()

        sol = solve_ivp(rhs, (first, last), initial, method="DOP853", dense_output=True,
                        rtol=tolerance, atol=tolerance*1.e-5)
        if not sol.success:
            raise ArithmeticError(sol.message)
        initial = sol.y[:, -1]
        for left, right in zip(sol.t[:-1], sol.t[1:]):
            count += 1
            h = right-left
            s = left+.5*h*(1.+nodes)
            y = sol.sol(s)
            c = (y-y[:, :1]) @ transform.T
            start, finish = (c @ edges.T+y[:, :1]).T.reshape(2, 4, n)
            gap = start-previous
            previous = finish
            jumps += np.sqrt(np.sum(gap*(mass @ gap.T).T, axis=1))
            derivative = ((2/h)*(c @ diff.T)).reshape(4, n, -1)
            terms = operator(s, y, on).reshape(4, n, -1)
            for j, (d, term) in enumerate(zip(derivative, terms)):
                r = mass @ d-term
                errors[j] += h*np.sqrt(.5*(weights @ np.sum(r*solve(r), axis=0)))
            b = y.reshape(4, n, -1)[1::2]
            observe(end*(1.-right), end*(1.-left), coefficients(nodes, b)*multipliers[1::2, None, None])
    return dict(steps=count, jumps=multipliers*jumps, residual=multipliers*errors,
                initial=multipliers[:, None]*previous)


def check(beta=1.8e-8, tolerance=1.e-8):
    run = prepare()
    if "unresolved" in run:
        return run
    op = {}
    try:
        _, probe, _ = model(run, operators=op)
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), stage="initial")
    basis = controls(op["penetration_m"].shape)
    trace = op["trace"]
    load = np.zeros(2)

    def record(a, b, motion):
        for i, z in enumerate(motion):
            load[i] += (b-a)*np.max(abs(basis @ (trace @ z)))

    result = backward(op["mass"], op["stiffness"], op["bulk"], op["stiffness_change"],
                      probe, 6.e-6, (.5e-6, 1.5e-6), 635.18, beta, tolerance, record)
    return dict(beta_s=beta, tolerance=tolerance, steps=result["steps"],
                jumps=result["jumps"].tolist(), residual=result["residual"].tolist(),
                reconstructed_shoe_gains_nrad_N=load.tolist())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--beta", type=float, default=1.8e-8)
    p.add_argument("--tolerance", type=float, default=1.e-8)
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
