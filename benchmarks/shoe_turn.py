"""Estimate warm-step turning points using one fixed physical corner."""
import argparse
import json

import numpy as np
from scipy.optimize import minimize_scalar, root

from os_physics import solid, contact_heat
from .shoe_branches import model
from .shoe_face import equations, heat_capacity, study
from .shoe_face_mesh import prolong
from .shoe_folds import dense_coupon
from .shoe_tree import FAILURES


def substitute(row, divisions):
    """Rebuild each balance using production mechanics and face integration."""
    mesh = model(1, 0., divisions=divisions)["structure"]
    x = np.asarray(mesh["nodes_m"])
    rise = np.asarray(row["end_K"])-300
    state = solid.solve(**mesh, delta_K=rise)
    stop = mesh["stops"][0]
    pressure = stop["stiffness_N_m3"]*(np.array(state["displacement_m"])[:, 0]-stop["gap_m"])
    outward = contact_heat.operator(x, stop["faces"], pressure, .01) @ (rise-20)
    dt, f = row["step_s"], row["consistent_fraction"]
    balance = dt*outward
    for ids, v, stress in zip(mesh["tetrahedra"], state["volume_m3"], state["stress_Pa"]):
        t = rise[ids]
        sensible = 1e6*((1-f)*t/4+f*(t.sum()+t)/20)
        work = 2e-5*(300+.5*t.mean())*stress[0]/4
        edges = x[ids[1:]]-x[ids[0]]
        gradient = np.linalg.solve(edges, t[1:]-t[0])
        flux = 10*np.linalg.solve(edges.T, gradient)
        balance[ids] += v*(sensible+work+dt*np.r_[-flux.sum(), flux])
    return float(max(abs(balance)))


def locate(warm_K, divisions=1, fraction=None, *, spacing_K=.5):
    """Maximize mixture at 2.5 s or minimize duration for a fixed mixture."""
    if not .001 <= spacing_K <= 1:
        raise ValueError("expected a corner sweep spacing in [.001,1] K")
    variable = fraction is None
    step = equations(divisions=divisions, consistent_fraction=0. if variable else fraction)
    if variable:
        _, P, volume, _ = dense_coupon(nodal=True, divisions=divisions)
        delta = heat_capacity(P, volume, "consistent")-heat_capacity(P, volume, "lumped")
    index = (divisions+1)**2-1  # x+, y+, z-
    initial = prolong(warm_K, divisions)-300
    seeds = {float(initial[index]): np.r_[np.delete(initial, index), 0. if variable else 2.5]}
    report = dict(divisions=divisions, corner_index=index, fixed_fraction=fraction,
                  spacing_K=spacing_K, trials=[])
    key = "consistent_fraction" if variable else "step_s"
    sign = -1 if variable else 1

    def evaluate(t):
        row = dict(corner_K=float(300+t))
        report["trials"].append(row)

        def residual(x):
            rise = np.insert(x[:-1], index, t)
            if variable:
                return step(rise, 2.5)[0]+x[-1]*(delta @ rise)
            return step(rise, x[-1])[0]

        seed = seeds[min(seeds, key=lambda v: abs(v-t))]
        result = root(residual, seed, tol=1e-11)
        rise = np.insert(result.x[:-1], index, t)
        f, dt = (float(result.x[-1]), 2.5) if variable else (fraction, float(result.x[-1]))
        row.update(candidate_K=(300+rise).tolist(), consistent_fraction=f, step_s=dt,
                   residual_J=float(max(abs(result.fun))))
        if not result.success or not row["residual_J"] < 1e-9:
            raise RuntimeError(result.message if not result.success else "large residual")
        if not 0 <= f <= 1 or not dt > 0 or min(rise) <= -300:
            raise ValueError("outside physical parameter domain")
        row.update(area_m2=step(rise, dt)[2], above_bath_K=max(0., max(rise)-20.))
        row["end_K"] = row.pop("candidate_K")
        seeds[t] = result.x
        return row

    def objective(t):
        return sign*evaluate(t)[key]

    try:
        sweep = []
        t = 16.5 if variable else 17.5
        while t > 11.:
            sweep.append((t, objective(t)))
            t -= spacing_K
            if len(sweep) >= 3 and sweep[-3][1] > sweep[-2][1] < sweep[-1][1]:
                break
        else:
            raise RuntimeError("no interior turn bracketed")
        bounds = (sweep[-1][0], sweep[-3][0])
        report["bracket_K"] = [300+t for t in bounds]
        result = minimize_scalar(objective, bounds=bounds, method="bounded",
                                 options={"xatol": 1e-6})
        if not result.success:
            raise RuntimeError(result.message)
        center = evaluate(result.x)
        h = min(.01, spacing_K/4)
        left, right = evaluate(result.x-h), evaluate(result.x+h)
        report["probe_K"] = h
        report["slopes_per_K" if variable else "slopes_s_K"] = [
            (center[key]-left[key])/h, (right[key]-center[key])/h]
        if not sign*center[key] < min(sign*left[key], sign*right[key]):
            raise RuntimeError("no local reversal at probe scale")
        report["turn"] = center
        report["substitution_J"] = substitute(center, divisions)
    except FAILURES as exc:
        report["unresolved"] = str(exc)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, nargs="+", default=[1, 2])
    parser.add_argument("--fraction", type=float, default=0.)
    parser.add_argument("--spacing-K", type=float, default=.5)
    args = parser.parse_args()
    warm = study()["trials"][2]
    if "end_K" not in warm:
        print(json.dumps(warm, allow_nan=False))
    else:
        for n, f in [(1, None)]+[(n, args.fraction) for n in args.divisions]:
            print(json.dumps(locate(warm["end_K"], n, f, spacing_K=args.spacing_K),
                             allow_nan=False), flush=True)
