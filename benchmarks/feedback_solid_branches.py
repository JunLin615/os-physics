"""Multiple starts for the fixed-footprint prism with a consistent heat capacity."""
import argparse
import json

import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import root
from scipy.sparse.linalg import splu

from os_physics import assembly, solve, transfer
from .feedback_solid import L, prism, illuminate, absorb


def setup(n, depth, order, displacement=None, *, axis_fractions=None, case=None):
    if case is None:
        case = prism(n, depth, axis_fractions=axis_fractions)
    elif axis_fractions is not None:
        raise ValueError("cannot grade a supplied prism")
    body = case["structure"]
    x = np.array(body["nodes_m"])
    cells = np.array(body["tetrahedra"])
    free = np.flatnonzero(x[:, 2] < L)
    k = np.array(case["conductivity_W_mK"])
    h = assembly._conduction(x, cells, body["material_ids"], k)[0][free][:, free]
    if displacement is None:
        displacement = np.zeros_like(x)
    info, points, weights, angles, _ = illuminate(
        case, displacement, np.full(len(x), 300.), 1., order=order)
    if not points:
        raise ValueError("beam missed")
    ids, b, coverage = transfer._project(points, x, case["triangles"], 1e-9)
    if coverage["uncovered_indices"]:
        raise ValueError("uncovered prism rays")
    B = np.zeros((len(points), len(x)))
    B[np.arange(len(points))[:, None], ids] = b
    B = B[:, free]
    active = np.flatnonzero(B.any(axis=0))
    # T_free = 300 + response @ q_rays. Only illuminated nodes enter optics.
    response = splu(h.tocsc()).solve(B.T)
    C = np.zeros((len(x), len(x)))
    for ids in cells:
        volume = np.linalg.det(x[ids[1:]]-x[ids[0]])/6
        C[np.ix_(ids, ids)] += 1e6*volume*(np.eye(4)+1.)/20
    return case, points, weights, angles, B, active, response, h.toarray(), C[np.ix_(free, free)], free


def attempts(system, watts, seeds, verify=True, *, fields=False):
    case, points, weights, angles, B, active, response, H, C, free = system
    if not 0 < watts < np.inf:
        raise ValueError("use positive incident power")

    def residual(d):
        q = absorb(watts*weights, angles, 300.+B[:, active] @ d)
        return d-response[active] @ q

    for seed in seeds:
        row = dict(seed_K=seed, incident_W=watts, missed_W=float(watts*(1-weights.sum())))
        try:
            initial = np.asarray(seed, float)
            if (initial.shape not in ((), (len(case["structure"]["nodes_m"]),))
                    or not np.isfinite(initial).all()):
                raise ValueError("need finite scalar or full nodal seed")
            start = (initial[free[active]] if initial.ndim else np.full(len(active), seed))-300.
            fit = root(residual, start, tol=1e-10)
            error = float(abs(fit.fun).max())
            row.update(error_K=error, calls=fit.nfev)
            if not fit.success or error > 1e-7:
                raise RuntimeError(fit.message)
            t = 300.+B[:, active] @ fit.x
            q = absorb(watts*weights, angles, t)
            temp = 300.+response @ q
            row.update(peak_K=float(temp.max()), absorbed_W=float(q.sum()),
                       optical_K=[float(t.min()), float(t.max())])
            if verify:
                load = dict(points_m=points, power_W=q.tolist(), total_W=float(q.sum()),
                            source="synthetic stationary prism", frame="bench")
                state = solve(dict(case, absorption=load))
                u = np.array(state["structure"]["displacement_m"])
                x = np.array(case["structure"]["nodes_m"])
                mid = np.array([L/2, L/2, 0.])
                ids, b, report = transfer._project([mid], x, case["triangles"], 1e-9)
                if report["uncovered_indices"]:
                    raise ValueError("uncovered material midpoint")
                row.update(midpoint_m=(b[0] @ u[ids[0]]).tolist(),
                           midpoint_K=float(b[0] @ np.array(state["temperature_K"])[ids[0]]),
                           assembly_error_K=float(abs(temp-np.array(state["temperature_K"])[free]).max()))
                if fields:
                    row.update(temperature_K=state["temperature_K"], displacement_m=u.tolist())
                row["growth_per_s"] = []
                for step in (.001, .0001):
                    slope = (absorb(watts*weights, angles, t+step)
                             -absorb(watts*weights, angles, t-step))/(2*step)
                    J = B.T @ (slope[:, None]*B)-H
                    row["growth_per_s"].append(float(eigvalsh(J, C)[-1]))
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            row.update(unresolved=str(exc))
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--depth", type=int, default=2)
    parser.add_argument("--order", type=int, default=3)
    parser.add_argument("--watts", type=float, default=4.)
    parser.add_argument("--seeds", type=float, nargs="+", default=[301., 305., 307., 311., 313., 315.])
    args = parser.parse_args()
    system = setup(args.n, args.depth, args.order)
    for row in attempts(system, args.watts, args.seeds):
        print(json.dumps(dict(n=args.n, depth=args.depth, order=args.order, **row),
                         allow_nan=False), flush=True)
