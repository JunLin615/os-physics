"""Exact smallest escaped weight with bounded continuous Bernstein coefficients."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
import json

import numpy as np

from os_physics import mesh


def masses(triangles, vertices, spans):
    """Integrate each trace function on the full face and clipped rectangle."""
    total, inside = defaultdict(Q), defaultdict(Q)
    for ids in triangles:
        face = vertices[ids]
        u, v = face[1:]-face[0]
        area = abs(u[0]*v[1]-u[1]*v[0])/2
        indices = list(combinations_with_replacement(range(3), 2))
        keys = [tuple(sorted((ids[i], ids[j]))) for i, j in indices]
        for key in keys:
            total[key] += area/6
        poly = list(np.eye(3, dtype=int)*Q(1))
        for axis, end in enumerate(spans):
            clipped = []
            for a, b in zip(poly[-1:]+poly[:-1], poly):
                x, y = a @ face[:, axis]-end, b @ face[:, axis]-end
                if x*y < 0:
                    clipped.append(a+x/(x-y)*(b-a))
                if y <= 0:
                    clipped.append(b)
            poly = clipped
        for b, c in zip(poly[1:], poly[2:]):
            m = np.array([poly[0], b, c])
            x, y = m[1:]-m[0]
            share = abs(x[0]*y[1]-x[1]*y[0])
            # Pull back lambda_i lambda_j to the clipped triangle.
            s = m.sum(axis=0)
            second = (np.outer(s, s)+m.T @ m)*(area*share/12)
            for key, (i, j) in zip(keys, indices):
                inside[key] += second[i, j]*(1 if i == j else 2)
    if sum(inside.values()) != spans[0]*spans[1]:
        raise ArithmeticError("incomplete clipped area")
    return total, inside


def minimum(total, inside, area):
    """Fill coefficients in order of decreasing in-footprint mass per unit area."""
    if not 0 < area <= sum(total.values()):
        raise ValueError("unattainable area")
    remaining, escaped = area, Q()
    for key in sorted(total, key=lambda k: inside.get(k, Q())/total[k], reverse=True):
        take = min(remaining, total[key])
        escaped += take*(1-inside.get(key, Q())/total[key])
        remaining -= take
        if not remaining:
            return escaped/area
    raise ArithmeticError("incomplete allocation")


def study(t, spans):
    # Integer coordinates on the ideal t by t face, scaled to four units.
    grid = mesh.solve([1, t, t], [1., float(t), float(t)], "plate")
    nodes = np.array(grid["nodes_m"])[:, 1:].astype(int)
    if not np.array_equal(nodes, np.array(grid["nodes_m"])[:, 1:]):
        raise ValueError("expected exact integer vertices")
    for i, j in product((0, 1), repeat=2):
        x = np.abs(nodes-[t*i, t*j]).astype(object)*Q(4, t)
        full, local = masses(grid["faces"]["x-"], x, spans)
        yield minimum(full, local, Q(spans[0]*spans[1], 9))


if __name__ == "__main__":
    for t in (1, 2, 4):
        for spans in ((1, 1), (1, 2), (2, 2)):
            print(json.dumps(dict(cells=t, spans=spans, minimum=list(study(t, spans))), default=str))
