"""Test whether reflecting a moving equilibrium gives a same-mesh solution."""
import argparse
import json

import numpy as np
from scipy.spatial import cKDTree

from os_physics import transfer
from .feedback_solid import absorb, illuminate
from .feedback_solid_branches import setup
from .feedback_solid_modes import compliance
from .feedback_solid_moving_search import search


def audit(result, *, case=None, lighting=illuminate):
    n, depth, order = result["n"], result["depth"], result["order"]
    case, _, _, _, _, _, _, H, _, free = setup(n, depth, order, case=case)
    body = case["structure"]
    x = np.array(body["nodes_m"])
    R = compliance(body, free)
    distance, swap = cKDTree(x).query(x[:, [1, 0, 2]])
    if distance.max() > 1e-12 or not np.array_equal(swap[swap], np.arange(len(x))):
        raise ValueError("incomplete prism reflection")
    perm = np.searchsorted(free, swap[free])
    if not np.array_equal(free[perm], swap[free]):
        raise ValueError("reflection changes the clamp")

    def heat(T, u):
        _, points, w, a, samples = lighting(case, u, T, result["incident_W"], order=order)
        if not points:
            raise ValueError("beam missed")
        ids, b, report = transfer._project(points, x, case["triangles"], 1e-9)
        if report["uncovered_indices"]:
            raise ValueError("uncovered material points")
        q = np.zeros(len(x))
        np.add.at(q, ids, b*absorb(w, a, samples)[:, None])
        return q[free]

    rows = []
    for j, state in enumerate(result["candidates"]):
        row = dict(candidate=j, peak_K=state["peak_K"])
        rows.append(row)
        try:
            T, u = np.array(state["temperature_K"]), np.array(state["displacement_m"])
            d = T[free]-300.
            reflected = u[swap][:, [1, 0, 2]]
            rebuilt = R @ d[perm]
            q = heat(T, u)
            mirrored = heat(T[swap], reflected)
            rebalanced = heat(T[swap], rebuilt)
            defect = H @ d[perm]-rebalanced
            contributions = dict(original=(H @ d-q)[perm],
                                 conduction=H @ d[perm]-(H @ d)[perm],
                                 clipping=q[perm]-mirrored,
                                 elasticity=mirrored-rebalanced)
            i = int(abs(defect).argmax())
            row.update(temperature_difference_K=float(abs(T-T[swap]).max()),
                       motion_difference_m=float(abs(u-reflected).max()),
                       rebuilt_motion_change_m=float(abs(rebuilt-reflected).max()),
                       node=int(free[i]), residual_W=float(defect[i]),
                       signed_W={k: float(v[i]) for k, v in contributions.items()},
                       max_abs_W={k: float(abs(v).max()) for k, v in contributions.items()},
                       closure_W=float(abs(defect-sum(contributions.values())).max()))
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
    return dict(n=n, depth=depth, order=order, incident_W=result["incident_W"],
                trials=result["trials"], rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, nargs="+", default=[4, 6])
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--watts", type=float, default=3.4777366)
    p.add_argument("--rises", type=float, nargs="+", default=[7., 11., 17.])
    args = p.parse_args()
    for n in args.n:
        print(json.dumps(audit(search(n, args.depth, args.order, args.watts, args.rises)),
                         allow_nan=False), flush=True)
