"""Compare direct clamp stress with nodal work for a common positive trace."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import json

import numpy as np

from os_physics import solve
from os_physics.monitor_bracket import _round
from .layer_centers import moment_rows, feasible
from .layer_spatial import model_for
from .layer_width import extreme


def fields(a, t, hot=True, *, clamp_splits=None, corner=False, interface_um=0):
    model, grid = model_for(a, t, hot, clamp_splits=clamp_splits,
                            corner=corner, interface_um=interface_um)
    del model["stress_extrema"], model["peak_band_Pa"]
    x = np.array(grid["nodes_m"])
    faces = {}
    for i, cell in enumerate(grid["tetrahedra"]):
        ids = [k for k in cell if x[k, 0] == 0]
        if len(ids) == 3:
            faces[i] = ids
    model["stress_points"] = {f"{i}-{k}": dict(cell=i, point_m=x[k].tolist())
                              for i, ids in faces.items() for k in ids}
    return x, faces, solve(model)["mechanics"]


def loads(x, faces, solid):
    direct, work = defaultdict(Q), defaultdict(Q)
    for i, ids in faces.items():
        s = {k: Q(solid["stress_points"][f"{i}-{k}"]["stress_Pa"][0]) for k in ids}
        u, v = np.array([[Q(c) for c in x[k, 1:]] for k in ids[1:]])-list(map(Q, x[ids[0], 1:]))
        mass = abs(u[0]*v[1]-u[1]*v[0])/12
        for j, k in combinations_with_replacement(ids, 2):
            direct[tuple(sorted((j, k)))] += mass*(sum(s.values())+s[j]+s[k])/5
    for i, f in enumerate(solid["reaction_N"]):
        if x[i, 0] == 0:
            work[i, i] -= Q(f[0])
    for pair, f in zip(solid["mid_edges"], solid["mid_reaction_N"], strict=True):
        j, k = sorted(pair)
        if x[j, 0] == x[k, 0] == 0:
            work[j, k] -= Q(f[0])/2
            work[j, j] -= Q(f[0])/4
            work[k, k] -= Q(f[0])/4
    return direct, work


def study(a, t, hot=True):
    x, faces, solid = fields(a, t, hot)
    direct, work = loads(x, faces, solid)
    yield from paired(a, t, x, faces, direct, work)


def paired(a, t, x, faces, direct, work):
    for side, fitted in ((0, False), (1, False), (1, True)):
        width = Q(.01)-Q(.0075) if fitted else Q(.0025)
        vertices = np.array([[Q(float(y)), abs(Q(float(z))-side*Q(.01))]
                             for y, z in x[:, 1:]], object)/[Q(.0025), width]
        rows = moment_rows(list(faces.values()), vertices, (1, 1), radial=True)
        test = feasible([(w, (b/w, c/w)) for w, b, c, _ in rows.values()], Q(1, 9), [Q(1, 4)]*2)
        result = dict(axial=a, transverse=t, reflected=bool(side), fitted=fitted)
        if not test["feasible"]:
            yield dict(result, **test)
            continue
        matrix = np.array(list(rows.values())).T
        target = np.array([Q(1, 9), Q(1, 36), Q(1, 36), Q(1, 45)])
        stress, weak = [np.array([values[key] for key in rows])*(9/(Q(.0025)*width))
                        for values in (direct, work)]
        def limits(cost):
            return [_round(sign*extreme(matrix, target, sign*cost)[0], -sign) for sign in (1, -1)]
        yield dict(result, feasible=True, direct_Pa=limits(stress), work_Pa=limits(weak),
                   difference_Pa=limits(stress-weak))


if __name__ == "__main__":
    for a, t in [(2, 4), (2, 8), (6, 8)]:
        for row in study(a, t):
            print(json.dumps(row, default=str, allow_nan=False), flush=True)
