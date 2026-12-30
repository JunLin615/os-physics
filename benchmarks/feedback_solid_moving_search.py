"""Search multiple moving prism equilibria at the same power on different meshes."""
import argparse
import json

import numpy as np
from scipy.optimize import least_squares, root

from os_physics import solve, transfer
from .feedback_solid import absorb, illuminate
from .feedback_solid_branches import setup
from .feedback_solid_modes import compliance


def moving_system(n, depth, order, watts, *, case=None, lighting=illuminate):
    if not 0 < watts < np.inf:
        raise ValueError("positive finite incident power required")
    case, _, weights, _, _, active, response, H, _, free = setup(n, depth, order, case=case)
    body = case["structure"]
    size = len(body["nodes_m"])
    # Exact static extension when all optical loads remain on active nodes.
    G = np.linalg.solve(H, np.eye(len(H))[:, active])
    extend = np.linalg.solve(G[active].T, G.T).T
    R = compliance(body, free) @ extend
    profile = response[active] @ weights
    outside = np.ones(size, dtype=bool)
    outside[free[active]] = False

    def source(d):
        T = np.full(size, 300.)
        T[free] += extend @ d
        u = R @ d
        info, points, w, angles, samples = lighting(case, u, T, watts, order=order)
        if not points:
            raise ValueError("beam missed")
        ids, b, report = transfer._project(points, body["nodes_m"], case["triangles"], 1e-9)
        if report["uncovered_indices"] or outside[ids].any():
            raise ValueError("uncovered or changed beam support")
        q = absorb(w, angles, samples)
        load = np.zeros(size)
        np.add.at(load, ids, q[:, None]*b)
        return load, T, u, info, points, q

    def residual(d):
        return d-G[active] @ source(d)[0][free[active]]

    return case, free, active, H, profile, source, residual


def search(n, depth, order, watts, rises, separation=1e-6, *, nodal_seeds=(), bounded=False, case=None,
           lighting=illuminate):
    if not 0 < separation < np.inf:
        raise ValueError("positive finite separation required")
    case, free, active, H, profile, source, residual = moving_system(n, depth, order, watts, case=case, lighting=lighting)
    size = len(case["structure"]["nodes_m"])
    trials, candidates = [], []
    starts = [dict(seed_peak_rise_K=rise) for rise in rises]
    starts.extend(dict(nodal_seed=i) for i in range(len(nodal_seeds)))
    for row in starts:
        trials.append(row)
        try:
            if "nodal_seed" in row:
                initial = np.asarray(nodal_seeds[row["nodal_seed"]], dtype=float)
                if initial.shape != (size,) or not np.isfinite(initial).all():
                    raise ValueError("finite full nodal temperatures required")
                start = initial[free[active]]-300.
                load, T, _, _, _, q = source(start)
                row.update(extension_error_K=float(abs(initial-T).max()),
                           frozen_residual_W=float(abs(H @ (T[free]-300.)-load[free]).max()),
                           frozen_absorbed_W=float(q.sum()))
            else:
                rise = row["seed_peak_rise_K"]
                if not 0 < rise < 60:
                    raise ValueError("peak rise must be between 0 and 60 K")
                start = rise*profile/profile.max()
            if bounded:
                fit = least_squares(residual, start, bounds=(0., 60.), gtol=1e-12,
                                    xtol=1e-12, ftol=1e-12, max_nfev=50)
            else:
                fit = root(residual, start, tol=1e-10)
            row.update(calls=fit.nfev, residual_K=float(abs(fit.fun).max()))
            if not fit.success or row["residual_K"] > 1e-7:
                raise RuntimeError(fit.message)
            load, T, u, info, points, q = source(fit.x)
            heat_error = float(abs(H @ (T[free]-300.)-load[free]).max())
            row.update(residual_W=heat_error, peak_K=float(T.max()))
            if heat_error > 1e-9:
                raise RuntimeError("free heat balance failed")
            for i, state in enumerate(candidates):
                distance = float(abs(T-state["temperature_K"]).max())
                if distance <= separation:
                    row.update(candidate=i, distance_K=distance)
                    break
            else:
                # Independently assemble the entire model with this optical load.
                power = dict(points_m=points, power_W=q.tolist(), total_W=float(q.sum()),
                             source="synthetic moving prism", frame="bench")
                check = solve(dict(case, absorption=power))
                dt = float(abs(T-check["temperature_K"]).max())
                du = float(abs(u-check["structure"]["displacement_m"]).max())
                row.update(assembly_error_K=dt, assembly_error_m=du)
                if dt > 1e-7 or du > 1e-12:
                    raise RuntimeError("assembly disagreement")
                row.update(candidate=len(candidates))
                candidates.append(dict(info, absorbed_W=float(q.sum()), peak_K=row["peak_K"],
                                       temperature_K=T.tolist(), displacement_m=u.tolist()))
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
    return dict(n=n, depth=depth, order=order, incident_W=watts, separation_K=separation,
                active_nodes=free[active].tolist(), trials=trials, candidates=candidates)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, nargs="+", default=[4, 6, 8])
    p.add_argument("--depth", type=int, nargs="+", default=[2, 4])
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--watts", type=float, default=3.4777366)
    p.add_argument("--rises", type=float, nargs="+", default=[2., 7., 11., 14., 17., 22., 30., 40., 50.])
    p.add_argument("--separation", type=float, default=1e-6)
    args = p.parse_args()
    for n in args.n:
        for depth in args.depth:
            try:
                result = search(n, depth, args.order, args.watts, args.rises, args.separation)
            except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
                result = dict(n=n, depth=depth, unresolved=str(exc))
            print(json.dumps(result, allow_nan=False), flush=True)
