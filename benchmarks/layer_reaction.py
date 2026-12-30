"""Separate projection arithmetic from replacing the original heat field."""
import json

import numpy as np

from os_physics import solve
from .layer_balance import assemble
from .layer_spatial import model_for


def check(grid, options, profile, solid, *, nodal):
    nodes, edges, stiffness, forces, u, _ = assemble(grid, options, profile, nodal=nodal)
    reference = (stiffness.sum(axis=0) @ u-forces.sum(axis=0)).reshape(-1, 3)
    mid = dict(zip(map(tuple, solid["mid_edges"]), solid["mid_reaction_N"], strict=True))
    actual = np.vstack((solid["reaction_N"], [mid[pair] for pair in edges]))
    clamp = nodes[:, 0] == 0
    weights = (1-nodes[clamp, 1]/.01)**2
    return dict(weighted_N=float(weights @ actual[clamp, 0]),
                reference_N=float(weights @ reference[clamp, 0]),
                net_N=actual[clamp].sum(axis=0).tolist(),
                max_component_error_N=float(abs(actual[clamp]-reference[clamp]).max()))


def study(transverse, fit):
    model, grid = model_for(2, transverse, True)
    for key in ("stress_points", "stress_extrema", "peak_band_Pa"):
        del model[key]
    model.update(rational_clip=True, exact_moments=True, fit=fit)
    rows = []
    for exact in (False, True):
        result = solve(dict(model, exact_projection=exact))
        if not exact:
            original = check(grid, model["mechanics"], model["rise_K"][:4],
                             result["mechanics"], nodal=False)
            mechanical = result["mechanics"]
        elif result["mechanics"] != mechanical:
            raise ArithmeticError("output projection changed the source-moment solve")
        # Deliberately re-import the returned nodal field as a different
        # thermal input. Keep the mechanical mesh and all loads fixed.
        values = result["rise_K"]
        replay = solve(dict(model, source=model["target"], rise_K=values))
        row = check(grid, model["mechanics"], values, replay["mechanics"], nodal=True)
        rows.append(dict(row, exact_projection=exact,
                         change_N=row["weighted_N"]-original["weighted_N"],
                         audit=result["projection_audit"], coverage=result["rational_coverage"]))
    return dict(transverse=transverse, fit=fit, original=original, replays=rows,
                exact_minus_sparse_N=rows[1]["weighted_N"]-rows[0]["weighted_N"])


if __name__ == "__main__":
    for n in (1, 2):
        for fit in (False, True):
            print(json.dumps(study(n, fit), allow_nan=False), flush=True)
