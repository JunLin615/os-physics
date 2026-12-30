"""Prolong the same first guesses and inspect simultaneous stop checks."""
import argparse
import json

import numpy as np

from os_physics.stop_starts import compare
from .shoe_branches import model
from .shoe_face import study
from .shoe_face_mesh import geometry, prolong


def request(divisions=2, halvings=2, relaxation=1., contact_W=1e-10, background=0.):
    grid = geometry(divisions)
    data = model(1, 0., divisions=divisions)
    data.pop("isothermal_groups")
    data["times_s"] = [0., 2.5]
    data["stop_feedback"].update(contact_tolerance_W=contact_W, relaxation=relaxation,
                                 background_W_m2K=background)
    for key in ("nodes_m", "tetrahedra"):
        if not np.array_equal(data["structure"][key], grid[key]):
            raise ValueError("coupon mesh differs from interpolation grid")
    fields = []
    for row in study()["trials"]:
        if "end_K" not in row:
            raise ArithmeticError("missing coarse root")
        fields.append(prolong(row["end_K"], divisions).tolist())
    return dict(model=data, first_trials_K=fields, halvings=halvings, iteration_traces=True)


def summary(result):
    for level in result["levels"]:
        for i, trial in enumerate(level["trials"]):
            row = dict(parts=len(level["times_s"])-1, seed=i)
            if "unresolved" in trial:
                failed = trial.get("failed_iteration", {})
                yield dict(row, unresolved=trial["unresolved"], interval=failed.get("interval"),
                           failed_checks=failed.get("failed_checks", [None])[-1])
                continue
            first = trial["accepted_iterations"][0]
            checks = first["failed_checks"]
            yield dict(row, iterations=trial["iterations"], end_force_N=trial["compression_N"][-1],
                       end_area_m2=trial["accepted_iterations"][-1]["active_area_m2"],
                       heat_J=sum(trial["heat_J"]),
                       first_pass={k: next(n for n, bad in enumerate(checks, 1) if k not in bad)
                                   for k in first["limits"]},
                       penultimate=checks[-2] if len(checks) > 1 else [])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--divisions", type=int, default=2)
    p.add_argument("--halvings", type=int, default=2)
    p.add_argument("--relaxation", type=float, default=1.)
    p.add_argument("--contact-W", type=float, default=1e-10)
    p.add_argument("--background", type=float, default=0., help="W/(m² K)")
    p.add_argument("--emit", action="store_true")
    args = vars(p.parse_args())
    emit = args.pop("emit")
    case = request(**args)
    print(json.dumps(case if emit else list(summary(compare(**case))), allow_nan=False))
