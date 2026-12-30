"""Propagate the frozen damping difference and the baseline velocity error together."""
import argparse
import json
from types import SimpleNamespace

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import splu

from .fixture_initial_ramp import prepare
from .fixture_mass_aperture import aperture, pitch
from .fixture_mass_residual import estimate
from .fixture_mass_rk import model
from .fixture_mass_space import in_plane, remesh


def joint(mass, stiffness, damping, load, probes, duration, gate, alpha, tolerance, *,
          material=None, observers=(None, None), velocities=(None, None)):
    """Scale the damped-minus-baseline increment by alpha times the ramp duration."""
    k = .5*(stiffness+stiffness.T)
    c = .5*(damping+damping.T)
    solve = splu(mass.tocsc()).solve
    n = len(load)
    scale = alpha*duration
    affine = extra = None
    if material is not None:
        change, beta, second, third = material
        change = .5*(change+change.T)
        affine = change, beta

        def extra(x):
            return x*x*(second[:, None]+third[:, None]*x)

    def rhs(x, y):
        u, w, q, z = y.reshape(4, n)
        first = x*load-k @ u-c @ (w/duration)
        difference = -k @ q-c @ (z/duration)
        if material is not None:
            first += x*(x*(second+x*third)-change @ (u+beta*w/duration))
            difference -= x*(change @ (q+beta*z/duration))
        a, b = solve(first), solve(difference)
        return np.r_[w, duration**2*a, z, duration**2*b-scale*z-w]

    sol = solve_ivp(rhs, (0., gate[1]/duration), np.zeros(4*n), method="DOP853",
                    dense_output=True, rtol=tolerance, atol=tolerance*1.e-12)
    if not sol.success:
        raise ArithmeticError(sol.message)
    base = estimate(sol, mass, k, c, load, probes, duration, gate, transfer_rate=alpha,
                    driver=extra, affine=affine, observe=observers[0], velocity=velocities[0])
    delta_path = SimpleNamespace(t=sol.t, sol=lambda x: scale*sol.sol(x)[2*n:])

    def forcing(x):
        return -alpha*(mass @ (sol.sol(x)[n:2*n]/duration))

    delta = estimate(delta_path, mass, k, c+alpha*mass, np.zeros(n), probes, duration, gate,
                     driver=forcing, affine=affine, observe=observers[1], velocity=velocities[1])
    for key, record in delta.items():
        record["base_velocity_nrad"] = base[key]["transfer_nrad"]
        record["combined_radius_nrad"] = record["radius_nrad"]+record["base_velocity_nrad"]
    return dict(steps=len(sol.t)-1, evaluations=sol.nfev, baseline=base, changes=delta)


def check(beta=1.8e-8, tolerances=(1.e-6, 1.e-8, 1.e-10), alpha=635.18, unpin=False,
          layers=2, plane_factor=1, reverse=False, pad_ratio=0., varying=False):
    if (not 0 <= beta < np.inf or not 0 < alpha < np.inf or not tolerances
            or not all(1.e-13 <= t < 1. for t in tolerances)):
        raise ValueError("positive alpha, nonnegative beta and tolerances in [1e-13, 1) required")
    run = prepare()
    if "unresolved" in run:
        return run
    run = remesh(in_plane(run, plane_factor), layers, reverse)
    probes, operators = {}, {}

    def register(body, free, volume):
        probes.update(area=aperture(body)[free], pitch=pitch(body, volume)[free])

    try:
        _, probes["point"], _ = model(run, geometry=register, operators=operators,
                                      unpin=unpin, pad_ratio=pad_ratio)
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), stage="initial")
    for key in ("point", "area"):
        probes[key+"_residual"] = probes[key]-probes["pitch"]
    m, k, bulk = (operators[name] for name in ("mass", "stiffness", "bulk"))
    load = operators["linear_force"][operators["free"]]
    gate, duration = (5.e-7, 1.5e-6), 6.e-6
    material = None
    if varying:
        material = (operators["stiffness_change"], beta, operators["quadratic_force"],
                    operators["cubic_force"])
    rows = []
    for tolerance in tolerances:
        try:
            row = joint(m, k, beta*bulk, load, probes, duration, gate, alpha, tolerance,
                        material=material)
        except ArithmeticError as exc:
            row = dict(unresolved=str(exc))
        rows.append(dict(tolerance=tolerance, **row))
    return dict(alpha_per_s=alpha, beta_s=beta, gate_s=gate, unpin=unpin, cases=rows,
                mechanical=run['mechanical'], reverse_z=reverse, pad_ratio=pad_ratio, varying=varying)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--alpha", type=float, default=635.18)
    p.add_argument("--beta", type=float, default=1.8e-8)
    p.add_argument("--tolerances", type=float, nargs="+", default=[1.e-6, 1.e-8, 1.e-10])
    p.add_argument("--layers", type=int, default=2)
    p.add_argument("--plane-factor", type=int, default=1)
    p.add_argument("--pad-ratio", type=float, default=0.)
    p.add_argument("--varying", action="store_true")
    p.add_argument("--reverse", action="store_true")
    p.add_argument("--unpin", action="store_true")
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
