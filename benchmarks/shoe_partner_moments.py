"""Integrate nonnested P1 temperatures against the one-brick mechanical mesh."""

import numpy as np

from .shoe_partner_depth import slab_grid
from .shoe_partner_return import basis


def _positive(vertices, distance):
    """Clip in fine barycentric coordinates by splitting a crossing edge."""
    i, j = distance.argmin(), distance.argmax()
    if distance[i] >= 0:
        yield vertices
    elif distance[j] > 0:
        a = distance[j]/(distance[j]-distance[i])
        split = a*vertices[i]+(1-a)*vertices[j]
        # The split vertex lies on the plane. Each child loses a strict
        # sign and both children together fill the parent tetrahedron.
        for k in (i, j):
            child, values = vertices.copy(), distance.copy()
            child[k], values[k] = split, 0.
            yield from _positive(child, values)


def _cut(vertices, distances):
    if not len(distances):
        yield vertices
        return
    for child in _positive(vertices, vertices @ distances[0]):
        yield from _cut(child, distances[1:])


def moments(depth, plane, shoe):
    """Mean per mechanical cell and volume-normalized cross and Gram matrices."""
    grid = slab_grid(depth, shoe, plane)
    x = np.asarray(grid["nodes_m"])
    scaled = x/[.02 if shoe else .001, .01, .01]
    cells = np.asarray(slab_grid(1, shoe, 1)["tetrahedra"])
    n = 8 if shoe else 4
    means = np.zeros((len(cells), len(x)))
    cross = np.zeros((n, len(x)))
    gram = np.zeros((n, n))
    rule = (1+np.eye(4))/20
    for j, cell in enumerate(cells):
        # The two intermediate corners of a cube simplex identify
        # its largest coordinate and its smallest (missing) coordinate.
        first = int(cell[1] if cell[1] in (1, 2, 4) else cell[2])
        last = 7-int(cell[2] if cell[1] in (1, 2, 4) else cell[1])
        a, c = first.bit_length()-1, last.bit_length()-1
        b = 3-a-c
        sides = np.array([scaled[:, a]-scaled[:, b], scaled[:, b]-scaled[:, c]])
        for ids in np.asarray(grid["tetrahedra"]):
            for local in _cut(np.eye(4), sides[:, ids]):
                points = local @ scaled[ids]
                ratio = abs(np.linalg.det(points[1:]-points[0]))
                coarse = basis(local @ x[ids], shoe)
                means[j, ids] += ratio*local.mean(axis=0)
                cross[:, ids] += (ratio/6)*(coarse.T @ rule @ local)
                gram += (ratio/6)*(coarse.T @ rule @ coarse)
    return means, cross, gram
