"""Check the damping contrast at common temperature under changed mechanical layers."""
import argparse
import json

import numpy as np

from .fixture_initial_ramp import prepare
from .fixture_mass_rk import integrate, model


def remesh(run, layers, reverse):
    """Preserve temperature at coarse x,y nodes, linear through thickness."""
    if type(layers) is not int or layers < 1 or type(reverse) is not bool:
        raise ValueError("positive mechanical depth count and boolean reversal required")
    nx, ny, _ = run["mechanical"]
    tx, ty, tz = run["thermal"]
    if tx % nx or ty % ny or tz != 1:
        raise ValueError("require nested in-plane nodes and one thermal layer")
    return dict(run, mechanical=(nx, ny, layers), reverse_z=reverse)


def check(layers=(1, 2, 4), betas=(0., 1.8e-8), tolerance=1.e-8, live=False):
    if (not layers or any(type(n) is not int or n < 1 for n in layers)
            or not betas or not all(0 <= beta < np.inf for beta in betas)
            or not 1.e-13 <= tolerance < 1.):
        raise ValueError("positive layers, nonnegative beta and tolerance in [1e-13, 1) required")
    run = prepare()
    if "unresolved" in run:
        return run
    gate, duration = (5.e-7, 1.5e-6), 6.e-6
    rows = []
    for n in layers:
        for reverse in (False, True):
            case = remesh(run, n, reverse)
            row = dict(mechanical=case["mechanical"], reverse_z=reverse, cases=[])
            rows.append(row)
            try:
                dynamics, probe, residual = model(case)
            except ArithmeticError as exc:
                row.update(unresolved=str(exc))
                continue
            row.update(free=len(probe), initial_residual_N=residual)
            for beta in betas:
                pair = dict(beta_s=beta)
                row["cases"].append(pair)
                try:
                    for name, alpha in (("baseline", 0.), ("damped", 635.18)):
                        acc = dynamics(alpha, beta, not live)
                        pair[name] = integrate(acc, probe, duration, gate, tolerance)
                    pair["change_nrad"] = pair["damped"]["mean_nrad"]-pair["baseline"]["mean_nrad"]
                except ArithmeticError as exc:
                    pair.update(unresolved=str(exc))
    return dict(thermal=run["thermal"], gate_s=gate, duration_s=duration, frozen=not live,
                tolerance=tolerance, rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--layers", type=int, nargs="+", default=[1, 2, 4])
    p.add_argument("--betas", type=float, nargs="+", default=[0., 1.8e-8])
    p.add_argument("--tolerance", type=float, default=1.e-8)
    p.add_argument("--live", action="store_true")
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
