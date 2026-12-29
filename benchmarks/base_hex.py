"""Independent Q2 brick check of the synchronized two-window support reading."""
import argparse
import json

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.sparse.linalg import splu

from .base_critical import support
from .base_rates import bound
from .base_sync import _propagate
from .base_time_bound import account_time


def assemble(divisions):
    """Consistent mass including moving clamp columns and integrated end chord."""
    import skfem as fem
    from skfem.helpers import dot
    from skfem.models.elasticity import lame_parameters, linear_elasticity

    if type(divisions) is not int or divisions < 1:
        raise ValueError("need a positive integer subdivision count")
    y = np.linspace(0., .1, divisions+1)
    mesh = fem.MeshHex.init_tensor(np.linspace(0., .2, 2*divisions+1), y, y)
    element = fem.ElementVector(fem.ElementHex2())
    volume = fem.Basis(mesh, element, intorder=5)
    facets = mesh.facets_satisfying(lambda p: p[0] == .2)
    end = fem.FacetBasis(mesh, element, facets=facets, intorder=5)
    free = volume.complement_dofs(volume.get_dofs(lambda p: p[0] == 0.))
    mass = fem.asm(fem.BilinearForm(lambda u, v, w: 1200*dot(u, v)), volume)
    stiffness = fem.asm(linear_elasticity(*lame_parameters(1.2e6, .25)), volume)
    rigid = np.zeros((volume.N, 3))
    for axis, indices in enumerate(volume.split_indices()):
        rigid[indices, axis] = 1.
    weights = fem.asm(fem.LinearForm(lambda v, w: v[2]), end)/(.1**2*.2)
    return (mass[free][:, free], stiffness[free][:, free], mass[free] @ rigid,
            weights[free], float(end.dx.sum()))


def _trace(m, k, load, weights, times, drive, damping, tau):
    solve = splu(m.tocsc()).solve
    n = len(weights)
    state = np.zeros(2*n+1)
    pieces = []
    for i, (a, b) in enumerate(zip(times, times[1:])):
        slope = (drive[i+1]-drive[i])/(b-a)

        def rhs(t, x):
            u, v = x[:n], x[n:2*n]
            acc = -solve(k @ u + load @ (drive[i]+(t-a)*slope))-damping*v
            return np.r_[v, acc, (weights @ u-x[-1])/tau]

        out = solve_ivp(rhs, (a, b), state, method="DOP853", dense_output=True,
                        atol=1e-15, rtol=1e-11)
        if not out.success:
            raise RuntimeError(out.message)
        state = out.y[:, -1]
        pieces.append(out.sol)
    knots = np.unique(np.concatenate([p.ts for p in pieces]))

    def signal(grid):
        result = np.empty_like(grid)
        idx = np.searchsorted(times[1:-1], grid)
        for i, piece in enumerate(pieces):
            mask = idx == i
            if np.any(mask):
                result[mask] = piece(grid[mask])[-1]
        return result

    return knots, signal


def _precise(square, projection, force, times, samples, damping, tau):
    """Ramp superposition by residues at distinct poles, fixed binary64 modal inputs."""
    from mpmath import mp
    with mp.workdps(50):
        c, lag = map(mp.mpf, (damping, tau))
        p = -1/lag
        knots = list(map(mp.mpf, times))
        result = [mp.zero]*len(samples)
        for value, weight, loads in zip(square, projection, force.T):
            k = mp.mpf(value)
            r = (-c+mp.sqrt(c*c-4*k))/2
            s = -c-r
            if r == s or p in (r, s):
                raise ValueError("residue check requires distinct poles")
            # 1/[z²(z²+c z+k)(1+lag z)] has a double pole at zero.
            poles = [(q, 1/(q*q*(2*q+c)*(1+lag*q))) for q in (r, s)]
            poles.append((p, lag/(p*p+c*p+k)))
            previous = mp.zero
            for i, (a, b) in enumerate(zip(knots, knots[1:])):
                slope = (mp.mpf(loads[i+1])-mp.mpf(loads[i]))/(b-a)
                change = (slope-previous)*weight
                previous = slope
                for j, sample in enumerate(samples):
                    t = mp.mpf(sample)-a
                    if t > 0:
                        transient = sum(v*mp.exp(q*t) for q, v in poles)
                        result[j] += change*((t-lag-c/k)/k+transient.real)
        return float(result[0]-result[1])


def study(divisions=1, *, precision_check=False, mass_per_s=216.83874299135):
    if not 0 <= mass_per_s < np.inf:
        raise ValueError("need finite nonnegative damping")
    _, _, times, drive, tau = support(1)
    m, k, load, weights, area = assemble(divisions)
    knots, signal = _trace(m, k, load, weights, times, drive, mass_per_s, tau)
    report = bound(knots, signal)
    square, modes = eigh(k.toarray(), m.toarray())
    projection = weights @ modes
    force = -drive @ load.T @ modes

    def modal(samples):
        return _propagate(square, projection, force, times, samples, mass_per_s, tau, True)

    windows, allowance = account_time(report, knots, times, signal, modal, 1e-14)
    for key in ("minimum", "maximum"):
        row = report[key]
        samples = row["samples_s"]
        a, b = modal(samples)[0]
        row["modal_rad"] = float(a-b)
        if precision_check:
            reading = _precise(square, projection, force, times, samples, mass_per_s, tau)
            row["residue_rad"] = reading
            row["modal_minus_residue_rad"] = float((a-b)-reading)
    return dict(divisions=divisions, free_dofs=len(weights), end_area_m2=area,
                frequency_Hz=float(np.sqrt(square[0])/(2*np.pi)), mass_per_s=mass_per_s,
                time_guard_rad=1e-14, windows=windows, time_bound_rad=allowance, **report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=1)
    parser.add_argument("--precision-check", action="store_true")
    parser.add_argument("--mass-per-s", type=float, default=216.83874299135)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
