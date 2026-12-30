"""Pair reflected quadratures without imposing symmetry on the thermal field."""
import argparse
import json

import numpy as np

from .feedback_solid import illuminate
from .feedback_solid_even import audit, search, symmetric_prism


def paired(case):
    body = case["structure"]
    x = np.asarray(body["nodes_m"])
    index = {tuple(point): i for i, point in enumerate(x)}
    try:
        swap = np.array([index[y, x0, z] for x0, y, z in x])
    except KeyError as exc:
        raise ValueError("unpaired node") from exc
    faces = {tuple(sorted(face)) for face in case["triangles"]}
    if {tuple(sorted(swap[list(face)])) for face in faces} != faces:
        raise ValueError("unpaired facets")

    def lighting(model, u, T, watts, *, order):
        if model is not case:
            raise ValueError("reflection belongs to another mesh")
        first = illuminate(case, u, T, watts/2, order=order)
        second = illuminate(case, u[swap][:, [1, 0, 2]], T[swap], watts/2, order=order)
        a, b = first[0], second[0]
        info = dict(intercepted_W=a["intercepted_W"]+b["intercepted_W"],
                    missed_W=a["missed_W"]+b["missed_W"],
                    gradient_norm=max(a["gradient_norm"], b["gradient_norm"]),
                    rays=a["rays"]+b["rays"])
        points = first[1]+[[y, x0, z] for x0, y, z in second[1]]
        return (info, points, *(np.concatenate(pair) for pair in zip(first[2:], second[2:])))

    return lighting


def study(n=6, depth=4, order=3, watts=3.4777366, rises=(7., 11., 17.)):
    case = symmetric_prism(n, depth)
    lighting = paired(case)
    result = search(n, depth, order, watts, rises, case=case, lighting=lighting)
    return audit(result, case=case, lighting=lighting)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=6)
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--watts", type=float, default=3.4777366)
    p.add_argument("--rises", type=float, nargs="+", default=[7., 11., 17.])
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
