"""Isolate thermal order and face projection in the synthetic fixture."""
import argparse
from itertools import product
import json

import numpy as np

from .fixture_gradient import brick
from .fixture_joint import contrasts
from .fixture_patch import summarize


def study(plane=2, layers=2, *, tetra=False, limit_nrad=20.):
    """Hold displacement spaces and contact rules fixed within each method."""
    if any(type(k) is not int or k < 1 for k in (plane, layers)):
        raise ValueError("positive integer mesh counts required")
    if type(limit_nrad) not in (float, int) or not 0 <= limit_nrad < np.inf:
        raise ValueError("nonnegative finite tilt limit required")
    settings = dict(plane=plane, layers=layers, gap_nm=17.21, bath_K=299.02,
                    modulus_slope_per_K=-.002)
    rows, tilt = [], {}

    def trial(method, solver, **opts):
        row = dict(method=method, **opts)
        rows.append(row)
        try:
            result = solver(**settings, **opts)
            angle = result["tilt_rad"]*1e9
            row.update(result, tilt_nrad=angle, margin_nrad=limit_nrad-abs(angle))
            return angle
        except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)

    for i, j in product(range(2), repeat=2):
        tilt[i, j] = trial("Q2", brick, curve_order=12, start_nm=0.,
                           thermal_orders=[i+1, i+1, j+1])
    out = dict(**settings, limit_nrad=limit_nrad, rows=rows,
               thermal_effects_nrad=contrasts(tilt, "pz"))
    if tetra:
        p2 = trial("P2", summarize, depth=3, initial_Pa=0.)
        out["Q1_brick_minus_P1_tet_nrad"] = (
            None if p2 is None or tilt[0, 0] is None else tilt[0, 0]-p2)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plane", type=int, default=2)
    parser.add_argument("--layers", type=int, default=2)
    parser.add_argument("--tetra", action="store_true")
    parser.add_argument("--limit-nrad", type=float, default=20.)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
