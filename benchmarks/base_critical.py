"""Sample a cantilever chord through ramp reversals and critical damping."""
import argparse
import json

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigvalsh, solve

from os_physics import mesh
from os_physics.base_response import history, sparse_history
from os_physics.solid_gauges import _samples
from os_physics.solid_modes import _system


def direct(structure, times, drive, samples, mass_per_s, weights, tau_s, *, observe=None):
    """Integrate free coordinates and one filtered projection, restarting at corners."""
    if (not np.all(np.diff(samples) >= 0) or not np.all(np.diff(times) > 0)
            or not np.all((samples >= times[0]) & (samples <= times[-1]))
            or not 0 < tau_s < np.inf or not 0 <= mass_per_s < np.inf):
        raise ValueError("need ordered in-range samples, positive lag and valid damping")
    free, k, m, mass, _ = _system(**structure)
    n = len(free)
    rigid = np.tile(np.eye(3), (len(mass)//3, 1))
    load = solve(m, mass[free] @ rigid, assume_a="pos")
    elastic = solve(m, k, assume_a="pos")
    projection = weights[free]
    state = np.zeros(2*n+1)
    raw, filtered = [], []
    for i, (start, end) in enumerate(zip(times, times[1:])):
        slope = (drive[i+1]-drive[i])/(end-start)

        def rhs(t, x):
            u, v = x[:n], x[n:2*n]
            acc = -elastic @ u - mass_per_s*v - load @ (drive[i]+(t-start)*slope)
            return np.r_[v, acc, (projection @ u-x[-1])/tau_s]

        out = solve_ivp(rhs, (start, end), state, method="DOP853", dense_output=True,
                        atol=1e-15, rtol=1e-11)
        if not out.success:
            raise RuntimeError(out.message)
        state = out.y[:, -1]
        if observe is not None:
            observe(out.sol)
        grid = samples[(samples >= start if i == 0 else samples > start) & (samples <= end)]
        if grid.size:
            values = out.sol(grid)
            raw.extend(projection @ values[:n])
            filtered.extend(values[-1])
    return np.array(raw), np.array(filtered)


def support(divisions):
    grid = mesh.solve([2*divisions, divisions, divisions], [.2, .1, .1], "bench")
    structure = dict(nodes_m=grid["nodes_m"], tetrahedra=grid["tetrahedra"], frame="bench",
                     materials=[dict(E_Pa=1.2e6, nu=.25, rho_kg_m3=1200)],
                     material_ids=[0]*len(grid["tetrahedra"]),
                     fixed=[3*i+d for i in grid["node_sets"]["x-"] for d in range(3)])
    # All end triangles have equal area, linear traces integrate by vertex means.
    weights = np.zeros((len(grid["nodes_m"]), 3))
    face = np.asarray(grid["faces"]["x+"])
    np.add.at(weights[:, 2], face.ravel(), 1/(face.size*grid["size_m"][0]))
    weights = weights.ravel()
    corners = np.array([0., .004, .011, .016, .03])
    drive = np.array([[0., 0., 0.], [0., .4, 1.], [.2, 0., -.7],
                      [0., 0., 0.], [0., 0., 0.]])
    tau = .005
    return structure, weights, corners, drive, tau


def audit(divisions=1, steps=8, ratio=None, mass_per_s=None, offsets_s=(0.,), *, observe=None):
    """Target critical damping by default, or hold mass damping fixed."""
    if mass_per_s is not None:
        if ratio is not None or not 0 <= mass_per_s < np.inf:
            raise ValueError("specify only one nonnegative damping control")
    elif ratio is None:
        ratio = 1.
    if type(steps) is not int or steps < 1 or (ratio is not None and not 0 <= ratio < np.inf):
        raise ValueError("positive integer steps and finite nonnegative damping ratio required")
    nominal = np.array([.0023, .0065, .011, .0145, .021, .027])
    offsets = np.asarray(offsets_s, float)
    if offsets.ndim != 1 or not offsets.size or not np.isfinite(offsets).all():
        raise ValueError("need finite common offsets")
    triggers = (nominal + offsets[:, None]).ravel()
    if triggers.min() < 0. or triggers.max() > .03:
        raise ValueError("offset leaves the 30 ms history")
    structure, weights, corners, drive, tau = support(divisions)
    _, k, m, _, _ = _system(**structure)
    omega = np.sqrt(eigvalsh(k, m)[0])
    damping = 2*ratio*omega if mass_per_s is None else mass_per_s
    ratio = damping/(2*omega)
    knots = np.r_[np.linspace(corners[:-1], corners[1:], steps, endpoint=False).T.ravel(),
                  corners[-1]]
    base = np.column_stack([np.interp(knots, corners, component) for component in drive.T])
    case = dict(structure=structure, source="synthetic instrument support",
                times_s=knots, base_m_s2=base, mass_per_s=damping, stiffness_s=0.)
    samples, indices = np.unique(np.r_[knots, triggers], return_inverse=True)
    raw, filtered = direct(structure, corners, drive, samples, damping, weights, tau, observe=observe)
    reference = filtered[indices[len(knots):]]

    def project(result):
        return np.asarray(result["relative_m"]).reshape(len(knots), -1) @ weights

    modal = project(history(**case))
    newmark = project(sparse_history(**case, observe=list(range(len(weights)//3))))

    def read(signal):
        trace = dict(times_s=knots, strain=signal, readout=dict(initial_strain=0., tau_s=tau))
        return np.asarray(_samples(trace, triggers)["indicated_strain"])

    exact_linear, estimated = read(modal), read(newmark)
    return dict(divisions=divisions, tetrahedra=len(structure["tetrahedra"]), steps_per_ramp=steps,
                frequency_Hz=omega/(2*np.pi), ratio=ratio, mass_per_s=damping,
                corners_s=corners.tolist(), base_m_s2=drive.tolist(), tau_s=tau,
                offsets_s=offsets.tolist(), nominal_s=nominal.tolist(),
                triggers_s=triggers.tolist(), reference_rad=reference.tolist(),
                modal_max_knot_error_rad=float(np.max(abs(modal-raw[indices[:len(knots)]]))),
                interpolation_rad=(exact_linear-reference).tolist(),
                integration_rad=(estimated-exact_linear).tolist(),
                total_rad=(estimated-reference).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=1)
    parser.add_argument("--steps", type=int, nargs="+", default=[4, 8, 16])
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--ratios", type=float, nargs="+")
    group.add_argument("--mass-per-s", type=float)
    args = parser.parse_args()
    ratios = [None] if args.mass_per_s is not None else args.ratios or [1-1e-10, 1., 1+1e-10]
    for ratio in ratios:
        for steps in args.steps:
            print(json.dumps(audit(args.divisions, steps, ratio, args.mass_per_s), allow_nan=False))
