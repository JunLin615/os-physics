"""Integrate the evolving mass-damping comparison with adaptive Runge-Kutta."""
import argparse
import json

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import diags
from scipy.sparse.linalg import splu

from .fixture_initial_ramp import prepare, temperatures
from .fixture_pressure import tangent
from .fixture_pressure_replay import replay
from .fixture_transfer import GAP, SIZE, basis, mesh, tetra_model
from .fixture_trilinear import assemble


def integrate(acceleration, probe, duration, gate, tolerance, *, observe=None):
    """Use elapsed ramp fraction as time and keep all state components in metres."""
    n = len(probe)
    start, end = gate
    length = np.linalg.norm(probe)

    def rhs(x, y):
        u, v = y[:n], y[n:2*n]/duration
        a = acceleration(x, u, v)
        return np.r_[y[n:2*n], duration**2*a, (probe @ u)/length]

    sol = solve_ivp(rhs, (0., end/duration), np.zeros(2*n+1), method="DOP853",
                    rtol=tolerance, atol=tolerance*1.e-12, dense_output=True)
    if not sol.success:
        raise ArithmeticError(sol.message)
    if observe is not None:
        observe(sol)
    a, b = sol.sol(np.array(gate)/duration)[-1]
    return dict(mean_nrad=length*(b-a)*duration/(end-start), steps=len(sol.t)-1,
                evaluations=sol.nfev)


def coefficients(body, field, rise, counts, state, *, operators=None):
    """Bulk stiffness is affine and thermal force is cubic in ramp fraction."""
    free = state["free"]
    dk, linear, *_ = assemble(body, field, counts, direction=rise)
    plus, minus = (assemble(body, field+sign*rise, counts, reference=field)[1]
                   for sign in (1., -1.))
    first = linear-dk @ state["initial"]
    if operators is not None:
        operators.update(linear_force=first, stiffness_change=dk[free][:, free],
                         quadratic_force=(.5*(plus+minus))[free],
                         cubic_force=(.5*(plus-minus)-linear)[free])
    return dk[free][:, free], first[free], (.5*(plus+minus))[free], (.5*(plus-minus)-linear)[free]


def release_horizontal(state):
    """Retain the static reference but release all horizontal datum DOFs in motion."""
    from scipy.sparse import csr_matrix

    free = state["free"]
    full = np.arange(len(state["initial"]))
    fixed = np.setdiff1d(full, free)
    if len(fixed) != 3 or np.any(fixed % 3 == 2) or np.any(state["initial"][fixed]):
        raise ValueError("expected three zero horizontal datum constraints")
    trace, *settings = state["cut_law"]
    if np.any(free[trace.nonzero()[1]] % 3 != 2):
        raise ValueError("expected vertical contact trace")
    restrict = csr_matrix((np.ones(len(free)), (np.arange(len(free)), free)),
                          shape=(len(free), len(full)))
    return dict(state, free=full, cut_law=(trace @ restrict, *settings))


def horizontal_pads(pads, ratio):
    """Return incremental x and y stiffness over the same bilateral pad faces."""
    from scipy.sparse import diags, kron

    if not 0 <= ratio < np.inf or pads.shape[0] % 3 or pads.shape[0] != pads.shape[1]:
        raise ValueError("nonnegative stiffness ratio and full three-component matrix required")
    rows, cols = pads.nonzero()
    if np.any(rows % 3 != 2) or np.any(cols % 3 != 2):
        raise ValueError("expected only vertical bilateral pad springs")
    return kron(pads[2::3, 2::3], diags([ratio, ratio, 0.]), format="csr")


def model(run, *, operators=None, geometry=None, unpin=False, pad_ratio=0.):
    if pad_ratio and not unpin:
        raise ValueError("horizontal pad compliance replaces the point constraints")
    start, end = temperatures(run, .01, 1)
    records = []
    replay(dict(run, tolerance_N=1.e-11), [start], 6.e-6, 2700., 0., 0.,
           observe=lambda state, frame, u: records.append(state))
    state, = records
    if unpin:
        state = release_horizontal(state)
    solid = run["mechanical"]
    coords = np.asarray(mesh(solid, SIZE, "bench")["nodes_m"])
    transfer = basis(coords, run["thermal"], "P1")
    settings = dict(plane=solid[0]//10, layers=solid[2], gap_nm=GAP)
    body = tetra_model(settings, run["depth"], run["reverse_z"])["structure"]
    dk, first, second, third = coefficients(body, transfer @ (start-(300.-299.98)),
                                            transfer @ (end-start), solid, state,
                                            operators=operators)
    free = state["free"]
    if geometry is not None:
        geometry(body, free, state["volume"])
    mass = 2700.*state["volume"][free][:, free]
    solve = splu(mass.tocsc()).solve
    if operators is not None:
        operators.update(free=free, volume=state['volume'], full_bulk=state['bulk'],
                         mass=mass, stiffness=state["stiffness"][free][:, free],
                         bulk=state["bulk"][free][:, free])
    bulk = state["bulk"][free][:, free]
    b = state["B"][:, free]
    support = b.T @ diags(state["springs"]*state["bilateral"]) @ b
    trace, shape, gap, order = state["cut_law"]
    initial = state["initial"][free]
    penetration = trace @ initial-gap
    stop, jac = tangent(penetration.reshape(shape), order)
    if operators is not None:
        operators.update(pads=support, stop=trace.T @ jac @ trace,
                         trace=trace, penetration_m=penetration.reshape(shape))
        operators.pop("horizontal", None)
    residual = (state["force"][free]-bulk @ initial-trace.T @ stop
                -b.T @ ((state["springs"]*state["bilateral"])*(b @ initial-state["gaps"])))
    if operators is not None:
        operators.update(residual_N=residual, cut_jacobian=jac)
    if pad_ratio:
        horizontal = horizontal_pads(support, pad_ratio)
        support = support+horizontal
        if operators is not None:
            operators["horizontal"] = horizontal
            operators["stiffness"] = operators["stiffness"]+horizontal
    probe = np.zeros_like(state["initial"])
    probe[state["probe_dofs"]] = [1.e9/.008, -1.e9/.008]

    def dynamics(alpha, beta, frozen):
        def acceleration(x, u, v):
            z = u+beta*v
            force = x*first-bulk @ z-support @ u
            change = trace @ u
            if frozen:
                reaction = jac @ change
            else:
                force += residual+x*(x*(second+x*third)-dk @ z)
                reaction = tangent((penetration+change).reshape(shape), order)[0]-stop
            return solve(force-trace.T @ reaction)-alpha*v
        return acceleration
    return dynamics, probe[free], float(np.max(abs(residual)))


def check(betas=(1.8e-8, 1.9e-8), tolerances=(1.e-6,), frozen=False):
    if (not betas or not tolerances or not all(0 <= x < np.inf for x in betas)
            or not all(1.e-13 <= x < 1. for x in tolerances)):
        raise ValueError("nonnegative damping and tolerances in [1e-13, 1) required")
    run = prepare()
    if "unresolved" in run:
        return run
    try:
        dynamics, probe, residual = model(run)
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), stage="initial")
    cases = []
    gate, duration = (5.e-7, 1.5e-6), 6.e-6
    for beta in betas:
        for tol in tolerances:
            row = dict(beta_s=beta, tolerance=tol)
            cases.append(row)
            try:
                for name, alpha in (("baseline", 0.), ("damped", 635.18)):
                    row[name] = integrate(dynamics(alpha, beta, frozen), probe, duration, gate, tol)
                row["change_nrad"] = row["damped"]["mean_nrad"]-row["baseline"]["mean_nrad"]
            except ArithmeticError as exc:
                row.update(unresolved=str(exc))
    return dict(gate_s=gate, duration_s=duration, frozen=frozen, initial_residual_N=residual,
                cases=cases)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--betas", type=float, nargs="+", default=[1.8e-8, 1.9e-8])
    p.add_argument("--tolerances", type=float, nargs="+", default=[1.e-6])
    p.add_argument("--frozen", action="store_true")
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
