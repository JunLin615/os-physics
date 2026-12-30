"""Continuous tensor heat elements independent of mechanical cell boundaries."""
from functools import partial
import json
from pathlib import Path

from os_physics._bow_elements import basis, overlap as line, thermal
from .bow_three import assembly as mechanics
from .bow_transient import transient


def assembly(case, thermal_degree, lateral_degree, *, n, p, m, q, density=2700.,
             heat_capacity=2.4e6, conductivity=150., film=1e4):
    mass, old, new, *_, row = mechanics(case, 1, 0, n=n, p=p, density=density)
    heat = thermal(case, n, p, m, q, heat_capacity=heat_capacity, conductivity=conductivity, film=film)
    return mass, old, new, *heat, row


def study(case, n, p, m, q):
    build = partial(assembly, n=n, p=p, m=m, q=q)
    frozen, coupled = [transient(case, feedback=flag, thermal_degree=m*q, assembly=build)
                       for flag in (False, True)]
    delta = [b["mean_change_rad"]-a["mean_change_rad"]
             for a, b in zip(frozen["windows"], coupled["windows"], strict=True)]
    return dict(cells=n, order=p, heat_cells=m, heat_order=q, feedback_rad=delta,
                frozen=frozen, coupled=coupled)


if __name__ == "__main__":
    case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
    case["patches_m"] = [.00025, .0002, .0002]
    for n, p in [(3, 2), (2, 3)]:
        for m, q in [(1, 4), (2, 2), (3, 2), (2, 3)]:
            print(json.dumps(study(case, n, p, m, q), allow_nan=False), flush=True)
