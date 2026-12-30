"""Evaluate frozen time residuals and propagate a passive energy estimate."""
import argparse
import json

import numpy as np
from numpy.polynomial import legendre
from scipy.sparse.linalg import splu

from .fixture_initial_ramp import prepare
from .fixture_mass_aperture import aperture, pitch
from .fixture_mass_rk import integrate, model


def _norm2(x, y):
    product = np.sum(x*y, axis=0)
    if not np.isfinite(product).all() or np.any(product < 0):
        raise ArithmeticError("invalid energy product")
    return product


def estimate(sol, mass, stiffness, damping, load, probes, duration, gate, *,
             driver=None, transfer_rate=None, affine=None, observe=None, velocity=None):
    """Reconstruct degree-seven pieces and jumps against symmetric equations.

    An optional additional driver must have degree at most seven on each piece.
    For affine=(dk,beta) require nonincreasing stiffness and passive damping.
    """
    if transfer_rate is not None and not 0 <= transfer_rate < np.inf:
        raise ValueError("finite nonnegative velocity transfer required")
    start, end = gate
    if sol.t[0] != 0. or not 0 <= start < end <= sol.t[-1]*duration:
        raise ValueError("trajectory from rest must cover gate")
    k = .5*(stiffness+stiffness.T)
    c = .5*(damping+damping.T)
    solve = splu(mass.tocsc()).solve
    g = np.stack(list(probes.values()), axis=1)
    gain = np.sqrt(_norm2(g, solve(g)))
    nodes, weights = legendre.leggauss(8 if affine is None else 9)
    basis = legendre.legvander(nodes, 7)
    if affine is None:
        transform = np.linalg.inv(basis)
    else:
        dk, beta = affine
        dk = .5*(dk+dk.T)
        transform = (np.arange(8)+.5)[:, None]*basis.T*weights
    diff = basis[:, :7] @ legendre.legder(np.eye(8))
    edges = legendre.legvander([-1., 1.], 7)
    result = np.zeros(len(probes))
    n = len(load)
    last = np.zeros(2*n)
    jumps = balance = kinematics = transfer = 0.
    cuts = np.unique(np.r_[sol.t[sol.t < end/duration], start/duration, end/duration])
    for a, b in zip(cuts[:-1], cuts[1:]):
        h = duration*(b-a)
        x = a+(b-a)/2*(1+nodes)
        data = sol.sol(x)[:2*n]
        # Center each row before differentiating in physical seconds.
        coeff = (data-data[:, :1]) @ transform.T
        derivative = (coeff @ diff.T)*(2/h)
        left, right = (coeff @ edges.T+data[:, :1]).T
        u, v = data[:n], data[n:]/duration
        du, dv = derivative[:n], derivative[n:]/duration
        gap = left-last
        last = right
        jump_u, jump_v = gap[:n], gap[n:]/duration
        elastic_jump = k @ jump_u
        if affine is not None:
            elastic_jump += a*(dk @ jump_u)
        jump_energy = np.sqrt(_norm2(jump_u, elastic_jump)+_norm2(jump_v, mass @ jump_v))
        remaining = end-max(start, a*duration)
        H = remaining/(end-start)
        J = H*(.5*(end+max(start, a*duration))-a*duration)
        jumps += H*np.sqrt(_norm2(jump_u, mass @ jump_u))+J*jump_energy
        d = v-du
        r = load[:, None]*x-mass @ dv-c @ v-k @ u
        if driver is not None:
            r += driver(x)
        elastic = k @ d
        if affine is not None:
            r -= x*(dk @ (u+beta*v))
            elastic += x*(dk @ d)
        energy2 = _norm2(d, elastic)+_norm2(r, solve(r))
        balance += J*h*np.sqrt(.5*(weights @ energy2))
        if transfer_rate is not None:
            # Integral of J, evaluated at the left endpoint.
            tail = max(start-a*duration, 0.)
            span = end-a*duration
            L = H*(span**2+span*tail+tail**2)/6
            transfer += transfer_rate*L*(jump_energy+h*np.sqrt(.5*(weights @ energy2)))
        drift = h*np.sqrt(.5*(weights @ _norm2(d, mass @ d)))
        kinematics += H*drift
        if velocity is not None:
            velocity(nodes, v)
        if observe is not None:
            # Local L1 allowances, including jumps, for propagation by other laws.
            observe(a*duration, h, nodes, u, drift+np.sqrt(_norm2(jump_u, mass @ jump_u)),
                    jump_energy+h*np.sqrt(.5*(weights @ energy2)))
        if a >= start/duration:
            result += (g.T @ (u @ weights))*(h/(2*(end-start)))
    values = {name: dict(mean_nrad=mean, radius_nrad=scale*(balance+kinematics+jumps),
                         energy_nrad=scale*balance, kinematic_nrad=scale*kinematics,
                         jumps_nrad=scale*jumps)
              for name, scale, mean in zip(probes, gain, result, strict=True)}
    if transfer_rate is not None:
        for key, scale in zip(probes, gain, strict=True):
            values[key]["transfer_nrad"] = scale*transfer
    return values


def check(beta=1.8e-8, tolerances=(1.e-8, 1.e-10), unpin=False):
    if not 0 <= beta < np.inf or not tolerances or not all(1.e-13 <= t < 1. for t in tolerances):
        raise ValueError("nonnegative beta and tolerances in [1e-13, 1) required")
    run = prepare()
    if "unresolved" in run:
        return run
    probes, operators = {}, {}

    def register(body, free, volume):
        probes.update(area=aperture(body)[free], pitch=pitch(body, volume)[free])

    try:
        dynamics, probe, residual = model(run, geometry=register, operators=operators, unpin=unpin)
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), stage="initial")
    probes["point"] = probe
    m, k, bulk = (operators[name] for name in ("mass", "stiffness", "bulk"))
    load = operators["linear_force"][operators["free"]]
    gate, duration = (5.e-7, 1.5e-6), 6.e-6
    cases = []
    for tolerance in tolerances:
        row = dict(tolerance=tolerance)
        cases.append(row)
        try:
            for name, alpha in (("baseline", 0.), ("damped", 635.18)):
                def observe(sol):
                    row[name] = estimate(sol, m, k, beta*bulk+alpha*m, load, probes, duration, gate)

                row[name+"_integration"] = integrate(dynamics(alpha, beta, True), probe,
                                                      duration, gate, tolerance, observe=observe)
            changes = {}
            for key in probes:
                a, b = (row[which][key] for which in ("baseline", "damped"))
                changes[key] = dict(mean_nrad=b["mean_nrad"]-a["mean_nrad"],
                                    radius_nrad=a["radius_nrad"]+b["radius_nrad"])
            row.update(changes=changes)
        except ArithmeticError as exc:
            row.update(unresolved=str(exc))
    return dict(beta_s=beta, gate_s=gate, unpin=unpin, initial_residual_N=residual, cases=cases)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--beta", type=float, default=1.8e-8)
    p.add_argument("--tolerances", type=float, nargs="+", default=[1.e-8, 1.e-10])
    p.add_argument("--unpin", action="store_true")
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
