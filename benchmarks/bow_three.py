"""Reuse a guide_bow three-rectangle sensor in a synthetic spring swap."""
from functools import partial
import json
from pathlib import Path

import numpy as np

from os_physics import solve
from os_physics._bow_patches import geometry
from .bow_patches import mean
from .bow_piecewise import matrices
from .bow_transient import transient


def assembly(case, thermal_degree, lateral_degree, *, n, p, density=2700.):
    length = case["width_m"]
    geometry(case["patches_m"], length)
    d, width, height = case["patches_m"]
    *forms, row = matrices(case, thermal_degree, lateral_degree, cells=(n,)*3, orders=(p,)*3,
                            density=density)
    center = mean(n, p, length, 0., width)
    outer = [mean(n, p, length, x, width) for x in (-d, d)]
    y = mean(n, p, length, 0., height)
    top = np.kron((2*center-sum(outer))/d, np.kron(y, np.eye(n*p+1)[-1]))
    row[:] = 0.
    row[-len(top):] = top
    return (*forms, row)


def compare(case, spaces):
    """Compare static endpoints with the same sensor under inertial feedback."""
    if (case.get("kind") != "guide_bow" or case.get("patches_m") is None
            or case.get("history") is not None or case.get("uncertainty") is not None):
        raise ValueError("a nominal three-patch guide_bow case is required")
    old = solve(case)
    new = solve(dict(case, tangent_N_m3=case["tangent_N_m3"][::-1]))
    results = []
    for n, p in spaces:
        build = partial(assembly, n=n, p=p)
        frozen, coupled = [transient(case, feedback=feedback, thermal_degree=6,
                                     lateral_degree=4, assembly=build)
                           for feedback in (False, True)]
        delta = [b["mean_change_rad"]-a["mean_change_rad"]
                 for a, b in zip(frozen["windows"], coupled["windows"], strict=True)]
        results.append(dict(cells=n, order=p, frozen=frozen, coupled=coupled, feedback_rad=delta,
                            initial_minus_trial_rad=coupled["initial_rad"]-old["trial_rad"],
                            final_minus_trial_rad=coupled["final_static_rad"]-new["trial_rad"]))
    return dict(patches_m=case["patches_m"], before=old, after=new, results=results)


if __name__ == "__main__":
    case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
    for patch in ((.0004, .0002, .0002), (.00025, .0002, .0002), (.0004, .0002, .001)):
        data = dict(case, degree=4, patches_m=list(patch))
        print(json.dumps(compare(data, [(1, 4), (2, 2), (3, 2), (2, 3)]), allow_nan=False),
              flush=True)
