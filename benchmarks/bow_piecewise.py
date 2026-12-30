"""Continuous nodal displacement on a regular box with global thermal modes."""
from functools import partial
import json
from pathlib import Path

from os_physics._bow_elements import line, mechanics
from .bow_plane import reference
from .bow_ramp import ramp


def matrices(case, thermal_degree, lateral_degree, *, cells, orders=(2, 2, 2), density=2700.):
    mass, old, new, B, sensor = mechanics(case, thermal_degree, lateral_degree,
                                          cells=cells, orders=orders, density=density)
    _, C, G = reference(dict(case, degree=1), thermal_degree, lateral_degree)
    return mass, old, new, B, C, G, sensor


def study(space, duration_us, *, orders=None):
    case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
    settings = dict(thermal_degree=6, lateral_degree=4)
    if isinstance(space, tuple):
        if orders is None:
            orders = (2, 2, 2)
        settings["assembly"] = partial(matrices, cells=space, orders=orders)
    elif orders is not None:
        raise ValueError("orders require a tuple of cell counts")
    else:
        case["degree"] = space
    frozen, coupled = [ramp(case, duration_us, feedback=feedback, **settings)
                       for feedback in (False, True)]
    delta = [b["mean_change_rad"]-a["mean_change_rad"]
             for a, b in zip(frozen, coupled, strict=True)]
    return dict(space=space, orders=orders, duration_us=duration_us, feedback_rad=delta,
                coupled=coupled, frozen=frozen)


if __name__ == "__main__":
    for duration in (0., .5, 2.):
        for space in (2, (1, 1, 1), 4, (2, 2, 2)):
            print(json.dumps(study(space, duration), allow_nan=False), flush=True)
