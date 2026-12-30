"""Recompute local prism turns with geometry inside the singularity equations."""
import argparse
import json

import numpy as np
from scipy.optimize import root

from os_physics import transfer
from .feedback_solid import absorb, illuminate
from .feedback_solid_branches import setup
from .feedback_solid_fold import turn
from .feedback_solid_modes import compliance


def moving(system, fixed, order, h=.001, *, lighting=illuminate):
    case, _, _, _, _, active, _, H, _, free = system
    if not 0 < h < 1:
        raise ValueError("choose an increment between 0 and 1 K")
    body = case["structure"]
    size = len(active)
    # T = G q for loads on the active material nodes only.
    G = np.linalg.solve(H, np.eye(len(H))[:, active])
    extend = np.linalg.solve(G[active].T, G.T).T
    R = compliance(body, free) @ extend
    outside = np.ones(len(body["nodes_m"]), dtype=bool)
    outside[free[active]] = False
    counts = []

    def source(d):
        T = np.full(len(outside), 300.)
        T[free] += extend @ d
        info, points, weights, angles, readings = lighting(case, R @ d, T, 1., order=order)
        if not points:
            raise ValueError("beam missed")
        ids, b, report = transfer._project(points, body["nodes_m"], case["triangles"], 1e-9)
        if report["uncovered_indices"] or outside[ids].any():
            raise ValueError("uncovered or changed beam support")
        q = np.zeros(len(T))
        np.add.at(q, ids, b*absorb(weights, angles, readings)[:, None])
        counts.append(info["rays"])
        return G[active] @ q[free[active]]

    def residual(x):
        d, w, v = x[:size], x[size], x[size+1:]
        slope = (source(d+h*v)-source(d-h*v))/(2*h)
        return np.r_[d-w*source(d), v-w*slope, v @ v-1.]

    start = np.r_[fixed["rise_K"], fixed["incident_W"], fixed["direction"]]
    fit = root(residual, start, tol=1e-9, options=dict(eps=1e-12))
    d, w = fit.x[:size], float(fit.x[size])
    error = float(abs(fit.fun).max())
    if not fit.success or w <= 0 or error > 1e-7:
        raise RuntimeError(f"unresolved moving turn {error}: {fit.message}")
    # Check nullity with separate coordinate differences and half the step.
    gradient = np.column_stack([(source(d+e)-source(d-e))/h for e in .5*h*np.eye(size)])
    left, values, right = np.linalg.svd(np.eye(size)-w*gradient)
    v, normal = right[-1], left[:, -1]
    curvature = []
    for step in (.01, .005):
        curvature.append(float(-w*normal @ (source(d+step*v)-2*source(d)+source(d-step*v))/step**2))
    return dict(incident_W=w, shift_W=w-fixed["incident_W"], peak_K=float(300.+(extend @ d).max()),
                rise_K=d.tolist(), direction=v.tolist(), singular=values.tolist(),
                power_projection_K_W=float(-normal @ source(d)),
                curvature_per_K=curvature, error=error, calls=fit.nfev, ray_counts=sorted(set(counts)))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, nargs="+", default=[4])
    p.add_argument("--depth", type=int, nargs="+", default=[2, 4])
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--rise", type=float, nargs="+", default=[10., 14.])
    p.add_argument("--h", type=float, default=.001)
    args = p.parse_args()
    for n in args.n:
        for depth in args.depth:
            system = setup(n, depth, args.order)
            for rise in args.rise:
                row = dict(n=n, depth=depth, order=args.order, initial_rise_K=rise, h_K=args.h)
                try:
                    row["fixed"] = turn(system, rise, args.h)
                    row["moving"] = moving(system, row["fixed"], args.order, args.h)
                except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
                    row.update(unresolved=str(exc))
                print(json.dumps(row, allow_nan=False), flush=True)
