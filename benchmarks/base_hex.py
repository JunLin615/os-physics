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


def footprint(bounds_m, allow_partial=False):
    """Report the active part of a y,z sensor and reject silent clipping."""
    if type(allow_partial) is not bool:
        raise ValueError("allow_partial must be boolean")
    box = np.asarray(bounds_m, float)
    if box.shape != (4,) or not np.isfinite(box).all():
        raise ValueError("supply y0 y1 z0 z1 in metres")
    box = box.reshape(2, 2)
    active = np.clip(box, 0., .1)
    if np.any(active[:, 1] <= active[:, 0]):
        raise ValueError("sensor must have positive overlap on both axes")
    if not allow_partial and np.any(active != box):
        raise ValueError("partial coverage requires explicit permission")
    requested = float(np.prod(box[:, 1]-box[:, 0]))
    area = float(np.prod(active[:, 1]-active[:, 0]))
    if not np.isfinite(requested) or area <= 0:
        raise ValueError("sensor area outside floating range")
    return dict(requested_m=box.ravel().tolist(), active_m=active.ravel().tolist(),
                requested_m2=requested, active_m2=area, coverage=area/requested)


def _axis_mean(nodes, start, stop):
    """Integrate the quadratic Lagrange trace on each intersected interval."""
    result = np.zeros(2*len(nodes)-1)
    for i, (a, b) in enumerate(zip(nodes, nodes[1:])):
        left, right = max(a, start), min(b, stop)
        if right <= left:
            continue
        mid = ((left-a)+(right-a))/(2*(b-a))
        half = (right-left)/(2*(b-a))
        # Mean of t² over [mid-half, mid+half].
        second = mid**2+half**2/3
        shape = np.array([1-3*mid+2*second, 4*(mid-second), 2*second-mid])
        result[2*i:2*i+3] += (right-left)/(stop-start)*shape
    return result


def assemble(divisions, *, bounds_m=None, allow_partial=False, return_permutation=False,
             transverse=None):
    """Consistent mass including moving clamp columns and integrated end chord."""
    import skfem as fem
    from skfem.helpers import dot
    from skfem.models.elasticity import lame_parameters, linear_elasticity

    if type(divisions) is not int or divisions < 1:
        raise ValueError("need a positive integer subdivision count")
    if transverse is None:
        transverse = (divisions, divisions)
    if len(transverse) != 2 or any(type(i) is not int or i < 1 for i in transverse):
        raise ValueError("need positive integer y and z counts")
    ny, nz = transverse
    y, z = (np.linspace(0., .1, i+1) for i in transverse)
    mesh = fem.MeshHex.init_tensor(np.linspace(0., .2, 2*divisions+1), y, z)
    scale = 20*np.array([divisions, ny, nz])[:, None]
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
    if bounds_m is None:
        weights = fem.asm(fem.LinearForm(lambda v, w: v[2]), end)/(.1**2*.2)
    else:
        y0, y1, z0, z1 = footprint(bounds_m, allow_partial)["active_m"]
        wy, wz = _axis_mean(y, y0, y1), _axis_mean(z, z0, z1)
        z_dofs = volume.split_indices()[2]
        tip = z_dofs[np.isclose(volume.doflocs[0, z_dofs], .2)]
        # Adjacent Q2 nodes on this uniform mesh are half a cell apart.
        iy, iz = np.rint(volume.doflocs[1:, tip]*scale[1:]).astype(int)
        weights = np.zeros(volume.N)
        weights[tip] = wy[iy]*wz[iz]/.2
    result = (mass[free][:, free], stiffness[free][:, free], mass[free] @ rigid,
              weights[free], float(end.dx.sum()))
    if return_permutation:
        # Component-major, then x, y, z with the last index varying fastest.
        component = np.empty(volume.N, int)
        for i, indices in enumerate(volume.split_indices()):
            component[indices] = i
        x, y, z = np.rint(volume.doflocs[:, free]*scale).astype(int)
        return (*result, np.lexsort((z, y, x, component[free])))
    return result


def _trace(m, k, load, weights, times, drive, damping, tau, *, integrate=False):
    solve = splu(m.tocsc()).solve
    n = len(weights)
    state = np.zeros(2*n+1+int(integrate))
    pieces = []
    for i, (a, b) in enumerate(zip(times, times[1:])):
        slope = (drive[i+1]-drive[i])/(b-a)

        def rhs(t, x):
            u, v = x[:n], x[n:2*n]
            acc = -solve(k @ u + load @ (drive[i]+(t-a)*slope))-damping*v
            lagged = x[2*n]
            response = np.r_[v, acc, (weights @ u-lagged)/tau]
            return np.r_[response, lagged] if integrate else response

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


def study(divisions=1, *, precision_check=False, mass_per_s=216.83874299135,
          bounds_m=None, allow_partial=False):
    if not 0 <= mass_per_s < np.inf:
        raise ValueError("need finite nonnegative damping")
    _, _, times, drive, tau = support(1)
    if bounds_m is None and allow_partial:
        raise ValueError("specify a sensor for partial coverage")
    m, k, load, weights, area = assemble(divisions, bounds_m=bounds_m, allow_partial=allow_partial)
    knots, signal = _trace(m, k, load, weights, times, drive, mass_per_s, tau)
    report = bound(knots, signal)
    if bounds_m is not None:
        report["sensor"] = footprint(bounds_m, allow_partial)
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
    parser.add_argument("--bounds-m", type=float, nargs=4, metavar=("Y0", "Y1", "Z0", "Z1"))
    parser.add_argument("--allow-partial", action="store_true")
    parser.add_argument("--precision-check", action="store_true")
    parser.add_argument("--mass-per-s", type=float, default=216.83874299135)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
