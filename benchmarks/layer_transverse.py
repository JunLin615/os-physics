"""Fixed physical Bernstein aperture on a nonmatching refined clamp."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import json

import numpy as np

from .layer_centers import moment_rows
from .layer_minimax import study
from .layer_paired_work import fields, loads
from .layer_spatial import model_for
from .layer_width import solve_basis


def coordinates(x):
    return np.array([[Q(y)/Q(.0025), (Q(.01)-Q(z))/(Q(.01)-Q(.0075))]
                     for y, z in x[:, 1:]])


def clip(transform):
    """Subtriangles in fine barycentrics where coarse barycentrics are nonnegative."""
    poly = list(np.eye(3, dtype=int)*Q(1))
    for column in transform.T:
        out = []
        for a, b in zip(poly[-1:]+poly[:-1], poly):
            x, y = a @ column, b @ column
            if x*y < 0:
                out.append(a+x/(x-y)*(b-a))
            if y >= 0:
                out.append(b)
        poly = out
    for b, c in zip(poly[1:], poly[2:]):
        yield np.array([poly[0], b, c])


def product(values, stress, area):
    """Integrate the outer product of two linear factors times linear stress."""
    total = values.sum(axis=0)
    gram = values.T @ values
    weighted = stress @ values
    return (sum(stress)*(np.outer(total, total)+gram)
            + np.outer(weighted, total)+np.outer(total, weighted)
            + 2*values.T @ (stress[:, None]*values))*(area/60)


def reference():
    _, grid = model_for(6, 8, True)
    x = coordinates(np.array(grid["nodes_m"]))
    faces = grid["faces"]["x-"]
    rows = moment_rows(faces, x, (1, 1), radial=True)
    keys = sorted(rows, key=lambda pair: sorted(tuple(x[k]) for k in pair))
    order = [tuple(sorted(tuple(x[k]) for k in pair)) for pair in keys]
    patches = []
    for ids in faces:
        if np.max(x[ids]) <= 1:
            local = {}
            for i, j in combinations_with_replacement(range(3), 2):
                pair = tuple(sorted((ids[i], ids[j])))
                if pair in rows:
                    local[i, j] = keys.index(pair)
            patches.append((np.column_stack((x[ids], [Q(1)]*3)).T, local))
    return order, np.array([rows[k] for k in keys]).T, patches


def channels(x, faces, solid):
    order, matrix, patches = reference()
    points = coordinates(x)
    direct = np.full(len(order), Q())
    nodal = {}
    covered = Q()
    for cell, ids in faces.items():
        triangle = points[ids]
        if np.max(triangle) > 1:
            continue
        stress = np.array([Q(solid["stress_points"][f"{cell}-{k}"]["stress_Pa"][0])
                           for k in ids])
        for basis, local in patches:
            transform = np.array([solve_basis(basis, [*p, Q(1)]) for p in triangle])
            if min(transform.max(axis=0)) < 0:
                continue
            for sub in clip(transform):
                a, b, c = sub @ triangle
                u, v = b-a, c-a
                area = abs(u[0]*v[1]-u[1]*v[0])/2
                covered += area
                integral = product(sub @ transform, sub @ stress, area)
                for (i, j), index in local.items():
                    direct[index] += integral[i, j]*(1 if i == j else 2)
            for a, b in combinations_with_replacement(range(3), 2):
                bary = (transform[a]+transform[b])/2
                if min(bary) < 0:
                    continue
                values = np.full(len(order), Q())
                for (i, j), index in local.items():
                    values[index] = bary[i]*bary[j]*(1 if i == j else 2)
                pair = tuple(sorted((ids[a], ids[b])))
                if not np.array_equal(nodal.setdefault(pair, values), values):
                    raise ArithmeticError("discontinuous trace")
    if covered != 1:
        raise ArithmeticError("incomplete aperture")
    # Transform fine nodal samples to Bernstein coefficients for loads().
    d, w = loads(x, faces, solid)
    interpolated, weak = np.full((2, len(order)), Q())
    for (i, j), value in nodal.items():
        coeff = 2*value-(nodal[i, i]+nodal[j, j])/2
        interpolated += d[i, j]*coeff
        weak += w[i, j]*coeff
    scale = 9/(Q(.0025)*(Q(.01)-Q(.0075)))
    defect = sum(abs(9*direct-scale*interpolated))
    return order, matrix, 9*direct, scale*weak, defect


def transfer(x, faces, solid):
    order, matrix, direct, weak, defect = channels(x, faces, solid)
    return (order, matrix, direct-weak), defect


if __name__ == "__main__":
    systems = []
    for corner, offset in [(False, 0), (True, 0), (True, -10), (True, 10)]:
        system, defect = transfer(*fields(6, 8, clamp_splits=1, corner=corner,
                                          interface_um=offset))
        systems.append(system)
        print(json.dumps(dict(refined=corner, interface_um=offset,
                              interpolation_bound_Pa=str(defect),
                              individual=study([system]), joint=study(systems)), allow_nan=False), flush=True)
