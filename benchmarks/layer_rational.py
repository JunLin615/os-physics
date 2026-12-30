"""Small mesh-transfer controls with exact geometric coverage."""
import json
from math import nextafter

import numpy as np

from os_physics import mesh, thermal_overlap


def grids():
    def box(shape, **kw):
        return mesh.solve(shape, [.02, .01, .01], "plate", **kw)
    for n in (3, 6):
        yield str(n), box([n, 1, 1]), box([2, 1, 1])
    yield "cross", box([2, 2, 1]), box([3, 1, 2])
    yield "mirror", box([2, 2, 1], mirror_axes="y", axis_fractions={"x": [0, .25, 1]}), box(
        [3, 1, 2], mirror_axes="z", axis_fractions={"x": [0, .25, .625, 1]})
    yield "ulp", box([2, 2, 1]), box(
        [2, 2, 1], axis_fractions={k: [0, nextafter(.5, 1), 1] for k in "xy"})


def affine(grid):
    return 10+np.asarray(grid["nodes_m"]) @ [200., -300., 400.]


def compare(source, target, exact):
    ab = thermal_overlap.operators(source, target, rational_clip=exact)
    ba = thermal_overlap.operators(target, source, rational_clip=exact)
    cross = ab["cross_m3"]
    forward, reverse = affine(source), affine(target)
    rhs = cross @ forward
    error = rhs-ab["gram_m3"] @ reverse
    return dict(audit=ab.get("rational_coverage"), reverse=ba.get("rational_coverage"),
                reciprocity_m3=float(abs(cross-ba["cross_m3"].T).max()),
                source_error=float(abs(ab["source_coverage_error"]).max()),
                target_error=float(abs(ab["target_coverage_error"]).max()),
                linear_K=float(abs(error/np.asarray(cross.sum(axis=1)).ravel()).max()),
                heat_error_J=float(1e6*(rhs.sum()-ab["source_m3"] @ forward)))


if __name__ == "__main__":
    for name, a, b in grids():
        print(json.dumps(dict(name=name, floating=compare(a, b, False),
                              rational=compare(a, b, True)), allow_nan=False), flush=True)
