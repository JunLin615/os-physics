"""Resolve a local fold of a synthetic P1 step with an axial thermal gradient."""
import json

import numpy as np
from scipy.optimize import brentq

from os_physics import solid, contact_heat, mesh as grid
from .shoe_branches import model
from .shoe_ode import moments
from .shoe_tree import _advance, FAILURES


def coupon():
    data = model(1, 0.)
    data.update(fixed_K={str(i): 300. for i in range(0, 8, 2)},
                isothermal_groups=[[1, 3, 5, 7]])
    return data


def geometry(divisions):
    if type(divisions) is not int or divisions < 1:
        raise ValueError("positive integer divisions required")
    return grid.solve([divisions]*3, [.02, .01, .01], "bench")


def dense_coupon(*, nodal=False, divisions=1, tolerance_N=1e-10, detached=False):
    """Build independent dense mechanics and free-plane heat balance from geometry."""
    if not 0 < tolerance_N < np.inf:
        raise ValueError("need positive finite mechanical tolerance")
    if not nodal and divisions != 1:
        raise ValueError("refinement requires nodal temperatures")
    mesh = geometry(divisions)
    x = np.array(mesh["nodes_m"])
    cells = np.array(mesh["tetrahedra"])
    n, m = len(x), len(cells)
    right = (x[:, 0] == .02).astype(float)
    # Left face fixed in x, y restrained at the right, z fixed at the base.
    free = np.flatnonzero(np.r_[x[:, 0], 1-right, x[:, 2]])
    E, alpha, spring = 70e9, 2e-5, 5e12
    K = np.zeros((3*n, 3*n))
    G = np.zeros((m, 3*n))
    conduction = np.zeros((n, n))
    centroid = np.zeros((m, n))
    fraction = right[cells].mean(axis=1)
    volume = np.zeros(m)
    faces = []
    for i, ids in enumerate(cells):
        D = np.c_[np.ones(4), x[ids]]
        v = volume[i] = abs(np.linalg.det(D))/6
        grad = np.linalg.inv(D)[1:]
        centroid[i, ids] = .25
        conduction[np.ix_(ids, ids)] += 10*v*(grad.T @ grad)
        G[i, ids] = grad[0]
        for a in range(3):
            for b in range(3):
                row = np.zeros(3*n)
                row[ids+n*a] += grad[b]/2
                row[ids+n*b] += grad[a]/2
                K += E*v*np.outer(row, row)
        face = ids[right[ids] == 1.]
        if len(face) == 3:
            faces.append(face)
    projection = centroid if nodal else np.column_stack((1-fraction, fraction))
    load = E*alpha*(G.T @ (volume[:, None]*projection))

    if detached:
        if not nodal:
            raise ValueError("use nodal=True for the detached operators")
        # Map independent element means to unconstrained axial travel.
        displacement = np.zeros((3*n, m))
        displacement[free] = np.linalg.solve(K[np.ix_(free, free)], E*alpha*G.T[free]*volume)
        stress = E*(G@displacement@centroid-alpha*centroid)
        return displacement[:n][right == 1.], centroid, volume, conduction, stress

    face_area = 5e-5/divisions**2

    def mechanics(t, *, nodal_tangent=False, flux_weight=None, return_gap=False):
        # Two tied planes or separate nodal rises.
        u = np.zeros(3*n)
        for _ in range(20):
            d = u[:n]-2e-6
            C = np.zeros_like(K)
            for face in faces:
                C[np.ix_(face, face)] += face_area*spring*moments(d[face])[0]
            residual = K@u-load@t
            residual[:n] += C[:n, :n]@d
            tangent = (K+C)[np.ix_(free, free)]
            if np.linalg.norm(residual[free]) < tolerance_N:
                break
            u[free] -= np.linalg.solve(tangent, residual[free])
        else:
            raise RuntimeError("contact equilibrium unresolved")
        if return_gap:
            return float(-np.max(d[right == 1.]))
        stress = E*(G@u-alpha*(projection@t))
        if not nodal or nodal_tangent:
            # The pressure vanishes on the moving cut, so the tangent uses
            # exactly the same positive-region mass matrix as the force.
            du = np.zeros_like(load)
            du[free] = np.linalg.solve(tangent, load[free])
            ds = E*(G@du-alpha*projection)
        if nodal:
            # Integrate pressure times both basis functions before applying
            # the spatially varying temperature difference to the bath.
            B = np.zeros_like(conduction)
            for face in faces:
                B[np.ix_(face, face)] += .01*face_area*spring*moments(d[face])[1]
            values = stress, B, float(C.sum()/spring)
            if flux_weight is not None and nodal_tangent:
                # dB times a fixed driving temperature. The moving edge
                # contributes zero because its pressure is zero.
                tangent_flux = np.zeros_like(B)
                for face in faces:
                    cubic = moments(d[face], flux_weight[face])[1]
                    tangent_flux[face] += .01*face_area*spring*(cubic @ du[face])
                return (*values, ds, tangent_flux)
            return (*values, ds) if nodal_tangent else values
        force = float((C[:n, :n]@d).sum())
        df = (C@du).sum(axis=0)
        return stress, ds, force, df, float(C.sum()/spring)

    if nodal:
        return mechanics, projection, volume, conduction
    return mechanics, projection, volume


def balance(initial_rise_K=0.):
    mechanics, projection, volume = dense_coupon()
    fraction = projection[:, 1]
    alpha = 2e-5
    old = mechanics([0., initial_rise_K])[0]

    def evaluate(t):
        stress, ds, force, df, area = mechanics([0., t])
        ds, df = ds[:, 1], df[1]
        stress = stress-old
        mid = 300+.5*(initial_rise_K+t)*fraction
        weight = volume*alpha*fraction
        stored = t-initial_rise_K+weight@(mid*stress)
        slope = 1+weight@(mid*ds+.5*fraction*stress)
        net = .01*force*(20-t)-.05*t
        change = .01*(df*(20-t)-force)-.05
        if net <= 0:
            raise ArithmeticError("nonpositive net heating on trial branch")
        return dict(end_K=300+t, compression_N=force, area_m2=area,
                    stored_J=float(stored), net_W=float(net), dt_s=float(stored/net),
                    derivative_s_K=float((slope*net-stored*change)/net**2))

    return evaluate


def substitute(end_K, dt):
    """Check the candidate using production mechanics and clipped face integration."""
    mesh = coupon()["structure"]
    theta = np.array([0., end_K-300]*4)
    state = solid.solve(**mesh, delta_K=theta)
    face = contact_heat.front(mesh["nodes_m"], mesh["stops"][0],
                              state["displacement_m"], 300+theta, 320., .01)
    cells = np.array(mesh["tetrahedra"])
    right = (cells % 2).mean(axis=1)
    mid = 300+.5*theta[cells].mean(axis=1)
    thermal = 2e-5*np.asarray(state["stress_Pa"])[:, 0]
    reversible = np.sum(right*mid*thermal*state["volume_m3"])
    loss = face["heat_W"]+.05*theta[1]
    return dict(compression_N=face["compression_N"], area_m2=face["active_area_m2"],
                residual_J=float(theta[1]+reversible+dt*loss))


def study():
    evaluate = balance()
    lo, hi = 12., 17.
    turn = brentq(lambda t: evaluate(t)["derivative_s_K"], lo, hi)
    fold = evaluate(turn)
    rows = []
    for offset in (-1e-5, 0., 1e-5, .1):
        dt = fold["dt_s"]+offset
        row = dict(dt_s=dt, detached_K=300., brackets=[], trials=[])
        rows.append(row)
        if offset == 0:
            row["unresolved"] = "estimated tangency, multiplicity not certified"
        else:
            def mismatch(t):
                return evaluate(t)["dt_s"]-dt

            for a, b in ((lo, turn), (turn, hi)):
                interval = dict(bounds_K=[300+a, 300+b])
                row["brackets"].append(interval)
                if mismatch(a)*mismatch(b) > 0:
                    interval["unresolved"] = "no sign change"
                    continue
                root = evaluate(brentq(mismatch, a, b))
                interval.update(root=root, residual_J=root["stored_J"]-dt*root["net_W"])
                try:
                    interval["substitution"] = substitute(root["end_K"], dt)
                except FAILURES as exc:
                    interval["substitution"] = dict(unresolved=str(exc))
        data = coupon()
        for seed in (0., 5e7):
            trial = dict(seed_Pa=seed)
            row["trials"].append(trial)
            try:
                result, _ = _advance(data, data["initial_K"], dt, 320., seed)
                trial.update(result)
            except FAILURES as exc:
                trial["unresolved"] = str(exc)
    return dict(fold=fold, steps=rows)


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
