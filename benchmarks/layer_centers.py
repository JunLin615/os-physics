"""Exact centroid feasibility for a positive trace with no support leakage."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
import json

import numpy as np

from os_physics import mesh
from .layer_leakage import masses


def moment_rows(triangles, vertices, spans, *, radial=False):
    full, local = masses(triangles, vertices, spans)
    available = {k: w for k, w in full.items() if w == local[k]}
    first = defaultdict(lambda: np.full(2, Q()))
    second = defaultdict(Q)
    for ids in triangles:
        face = vertices[ids]
        u, v = face[1:]-face[0]
        weight = abs(u[0]*v[1]-u[1]*v[0])/12
        for i, j in combinations_with_replacement(ids, 2):
            key = tuple(sorted((i, j)))
            if key in available:
                # Normalized lambda_i lambda_j has barycentric means
                # (1 + multiplicity of each vertex) / 5.
                points = np.vstack((face, vertices[i], vertices[j]))
                sums = points.sum(axis=0)
                first[key] += weight*sums/5
                if radial:
                    second[key] += weight*(sums @ sums+(points*points).sum())/30
    if radial:
        return {key: (w, *first[key], second[key]) for key, w in available.items()}
    return [(w, tuple(first[k]/w)) for k, w in available.items()]


def feasible(rows, area, target):
    """Check every edge normal of the fixed-area centroid polygon."""
    if area <= 0:
        raise ValueError("positive effective area required")
    if sum(w for w, _ in rows) < area:
        return dict(feasible=False, reason="area")
    normals = {(Q(1), Q()), (Q(), Q(1))}
    for (_, (x, y)), (_, (u, v)) in combinations(rows, 2):
        if y != v:
            normals.add((Q(1), (u-x)/(y-v)))
    for a, b in sorted(normals):
        costs = sorted((a*x+b*y, w) for w, (x, y) in rows)
        limits = []
        for order in (costs, reversed(costs)):
            left, moment = area, Q()
            for cost, mass in order:
                take = min(mass, left)
                moment += take*cost
                left -= take
                if not left:
                    break
            limits.append(moment/area)
        value = a*target[0]+b*target[1]
        if not limits[0] <= value <= limits[1]:
            return dict(feasible=False, reason="centroid", direction=[a, b],
                        limits=limits, requested=value)
    return dict(feasible=True)


def study(t, spans):
    grid = mesh.solve([1, t, t], [1., float(t), float(t)], "plate")
    nodes = np.array(grid["nodes_m"])[:, 1:]
    if not np.array_equal(nodes, nodes.astype(int)):
        raise ValueError("expected exact integer vertices")
    for i, j in product((0, 1), repeat=2):
        x = np.abs(nodes.astype(int)-[t*i, t*j]).astype(object)*Q(4, t)
        rows = moment_rows(grid["faces"]["x-"], x, spans)
        yield feasible(rows, Q(spans[0]*spans[1], 9), [Q(n, 4) for n in spans])


if __name__ == "__main__":
    for t, spans in [(2, (1, 1)), (4, (1, 1)), (4, (1, 2)), (4, (2, 2)), (8, (1, 1))]:
        print(json.dumps(dict(cells=t, spans=spans, corners=list(study(t, spans))), default=str))
