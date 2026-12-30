"""Split frozen quadrature defects from nonlinear moving-source re-equilibration."""
import argparse
import json

import numpy as np

from .feedback_solid_moving_quadrature import study
from .feedback_solid_moving_search import moving_system


def split(residual, start, end, step):
    """Evaluate F(d) = d - G q(d) in active-node kelvin at the target order."""
    if not 0 < step < 1:
        raise ValueError("use a difference step between zero and one kelvin")
    f = residual(start)
    J = np.column_stack([(residual(start+v)-residual(start-v))/(2*step)
                         for v in step*np.eye(len(start))])
    linear = np.linalg.solve(J, -f)
    peak = int(np.argmax(start))
    row = dict(step_K=step, frozen_defect_K=float(abs(f).max()),
               condition_2=float(np.linalg.cond(J)), linear_K=float(linear[peak]),
               linear_norm_K=float(abs(linear).max()))
    if end is None:
        return row
    delta = end-start
    final = residual(end)
    # F(end) = F(start) + J delta + r. Keep final solver error separate.
    rem = final-f-J @ delta
    nonlinear, solve_error = np.linalg.solve(J, np.column_stack([-rem, final])).T
    row.update(shift_K=float(delta[peak]), nonlinear_K=float(nonlinear[peak]),
               nonlinear_norm_K=float(abs(nonlinear).max()),
               residual_norm_K=float(abs(rem).max()),
               solve_norm_K=float(abs(solve_error).max()),
               closure_K=float(abs(delta-linear-nonlinear-solve_error).max()))
    return row


def audit(n=4, depth=2, watts=3.47805, order=3, target=7, rises=(7., 13., 13.8),
          steps=(.001, .0001)):
    result = study(n, depth, watts, order, (target,), rises)
    source, finer = result["source"], result["targets"][0]
    out = dict(n=n, depth=depth, incident_W=watts, order=order, target=target,
               seeds=source["trials"], trials=finer.get("trials", []))
    if "unresolved" in finer:
        return dict(out, unresolved=finer["unresolved"])
    _, free, active, _, _, _, residual = moving_system(n, depth, target, watts)
    nodes = free[active]
    for row in out["trials"]:
        seed = source["candidates"][row["nodal_seed"]]
        start = np.array(seed["temperature_K"])[nodes]-300.
        row.update(node=int(nodes[start.argmax()]), peak_before_K=seed["peak_K"], split=[])
        end = None
        if "candidate" in row:
            state = finer["candidates"][row["candidate"]]
            end = np.array(state["temperature_K"])[nodes]-300.
        for step in steps:
            try:
                row["split"].append(split(residual, start, end, step))
            except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
                row["split"].append(dict(step_K=step, unresolved=str(exc)))
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=4)
    p.add_argument("--depth", type=int, default=2)
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--target", type=int, default=7)
    p.add_argument("--watts", type=float, default=3.47805)
    p.add_argument("--rises", type=float, nargs="+", default=[7., 13., 13.8])
    p.add_argument("--steps", type=float, nargs="+", default=[.001, .0001])
    print(json.dumps(audit(**vars(p.parse_args())), allow_nan=False))
