"""Local moving power turns with reflected quadrature and released pair solves."""
import argparse
import json

import numpy as np

from os_physics import solve
from .feedback_solid import L
from .feedback_solid_grade import grade
from .feedback_solid_moving_search import moving_system
from .feedback_solid_dual_clip import paired, search, symmetric_prism
from .feedback_solid_motion_turn import moving, setup, turn


def graded_prism(n, depth, horizontal, vertical):
    case = symmetric_prism(n, depth)
    if horizontal == vertical == 1:
        return case
    axes = grade(n, depth, horizontal, vertical)
    body = case["structure"]
    x = np.asarray(body["nodes_m"])
    indices = np.rint(x/L*[n, n, depth]).astype(int)
    # Construct the outer half from the inner half to preserve x+y=L.
    lateral = np.array(axes["x"])
    lateral[n//2+1:] = 1-lateral[:n//2][::-1]
    z = np.array(axes["z"])
    if np.any(np.diff(lateral) <= 0) or np.any(np.diff(z) <= 0):
        raise ValueError("grading collapsed an interval")
    if horizontal != 1:
        x[:, :2] = lateral[indices[:, :2]]*L
    if vertical != 1:
        x[:, 2] = z[indices[:, 2]]*L
    cells = np.asarray(body["tetrahedra"])
    if not (np.linalg.det(x[cells[:, 1:]]-x[cells[:, :1]]) > 0).all():
        raise ValueError("nonpositive graded volume")
    body["nodes_m"] = x.tolist()
    return case


def study(n=8, depth=4, order=3, rise=11., h=.001, offset=.001, horizontal=1., vertical=1.):
    case = graded_prism(n, depth, horizontal, vertical)
    lighting = paired(case)
    system = setup(n, depth, order, case=case)
    _, _, _, _, _, active, _, _, _, free = system
    nodes = free[active]
    fixed = turn(system, rise, h)
    fold = moving(system, fixed, order, h, lighting=lighting)
    result = dict(n=n, depth=depth, order=order, h_K=h, rise_K=rise, offset_W=offset,
                  horizontal=horizontal, vertical=vertical,
                  active_nodes=nodes.tolist(), nodes_m=case["structure"]["nodes_m"],
                  fixed=fixed, moving=fold)
    _, _, _, H, _, source, _ = moving_system(n, depth, order, fold["incident_W"],
                                             case=case, lighting=lighting)
    load, temp, motion, _, points, power = source(np.array(fold["rise_K"]))
    residual = float(abs(H @ (temp[free]-300.)-load[free]).max())
    absorption = dict(points_m=points, power_W=power.tolist(), total_W=float(power.sum()),
                      source="synthetic paired moving turn", frame="bench")
    check = solve(dict(case, absorption=absorption))
    dt = float(abs(temp-check["temperature_K"]).max())
    du = float(abs(motion-check["structure"]["displacement_m"]).max())
    result.update(residual_W=residual, assembly_error_K=dt, assembly_error_m=du)
    if residual > 1e-9 or dt > 1e-7 or du > 1e-12:
        return dict(result, unresolved="turn heat or assembly disagreement")
    slope, curvature = fold["power_projection_K_W"], fold["curvature_per_K"][-1]
    if not 0 < offset < fold["incident_W"] or not slope*curvature:
        return dict(result, unresolved="invalid offset or degenerate projection")
    watts = float(fold["incident_W"]-np.sign(slope*curvature)*offset)
    delta = np.sqrt(abs(2*slope*offset/curvature))*np.array(fold["direction"])
    seeds = []
    for sign in (-1, 1):
        initial = np.full(len(case["structure"]["nodes_m"]), 300.)
        initial[nodes] += fold["rise_K"]+sign*delta
        seeds.append(initial)
    pair = search(n, depth, order, watts, (), nodal_seeds=seeds, case=case, lighting=lighting)
    result["pair"] = pair
    for row in pair["trials"]:
        row.pop("extension_error_K", None)
    if len(pair["candidates"]) != 2:
        return dict(result, unresolved="did not recover two distinct neighbors")
    a, b = pair["candidates"]
    result["difference_K"] = float(abs(np.subtract(a["temperature_K"], b["temperature_K"])).max())
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=8)
    p.add_argument("--depth", type=int, nargs="+", default=[4, 6])
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--rise", type=float, nargs="+", default=[11., 15.])
    p.add_argument("--h", type=float, default=.001)
    p.add_argument("--horizontal", type=float, default=1.)
    p.add_argument("--vertical", type=float, default=1.)
    p.add_argument("--offset", type=float, default=.001)
    args = vars(p.parse_args())
    depths, rises = args.pop("depth"), args.pop("rise")
    for depth in depths:
        for rise in rises:
            try:
                row = study(**args, depth=depth, rise=rise)
            except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
                row = dict(**args, depth=depth, rise=rise, unresolved=str(exc))
            print(json.dumps(row, allow_nan=False), flush=True)
