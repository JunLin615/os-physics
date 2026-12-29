"""Compare the moving contact set between independently integrated P1 grids."""
import json
from itertools import product

import numpy as np

from os_physics import solve
from .shoe_restart import coupon, reference


def surface(shape, times):
    case, node = coupon(*shape)
    mesh = case["structure"]
    ref = reference(mesh, gap_m=5.15e-6, watch=node, sample_s=times)
    ids = ref["nodes"]
    faces = np.searchsorted(ids, mesh["stops"][0]["faces"])
    patch = dict(nodes_m=np.asarray(mesh["nodes_m"])[ids].tolist(), triangles=faces.tolist())
    return patch, ref


def study(times=(0., .5, .75, 1.)):
    base, first = surface((2, 2, 1), times)
    for shape in product((2, 4), (2, 4), (1, 2)):
        if shape == (2, 2, 1):
            continue
        try:
            patch, second = surface(shape, times)
            patch["triangles"] = [face[::-1] for face in patch["triangles"]]
            rows = []
            for a, b in zip(first["samples"], second["samples"]):
                result = solve(dict(kind="overlap", frame="coupon", a=base, b=patch,
                                    signed_pressure_Pa=dict(a=a["signed_pressure_Pa"],
                                                            b=b["signed_pressure_Pa"])))
                rows.append(dict(time_s=a["time_s"], **result["contact_area"]))
            yield dict(shape=shape, base_switch_s=first["switch_s"],
                       switch_s=second["switch_s"], samples=rows)
        except (ValueError, RuntimeError) as exc:
            yield dict(shape=shape, unresolved=str(exc))


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row), flush=True)
