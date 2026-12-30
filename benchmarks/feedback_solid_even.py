"""Conforming prism triangulation invariant under x/y interchange."""
import argparse
import json

import numpy as np

from .feedback_solid import L, prism
from .feedback_solid_mirror import audit
from .feedback_solid_moving_search import search


def symmetric_prism(n, depth):
    if n % 2:
        raise ValueError("even divisions required at the diagonal midpoint")
    case = prism(n, depth)
    body = case["structure"]
    x = np.array(body["nodes_m"])
    ijk = np.rint(x/L*[n, n, depth]).astype(int)
    ids = {tuple(a): i for i, a in enumerate(ijk)}
    x = ijk/[n, n, depth]*L
    triangles, cells = [], []
    for i in range(n):
        for j in range(n-i):
            a, b, c = (i, j), (i+1, j), (i, j+1)
            d = (i+1, j+1)
            # Flip the diagonal in each square crossed by x=y.
            if i == j:
                faces = [(a, c, d), (a, d, b)]
            elif i+j == n-1:
                faces = [(a, c, b)]
            else:
                faces = [(a, c, b), (b, c, d)]
            for face in faces:
                triangles.append([ids[(*p, 0)] for p in face])
                # Each shared vertical face has the same diagonal from
                # both sides. Reflected vertices share an ordering key
                # but never occur together in one of these triangles.
                order = sorted(face, key=sorted)
                for k in range(depth):
                    lower = [ids[(*p, k)] for p in order]
                    upper = [ids[(*p, k+1)] for p in order]
                    for t in range(3):
                        cell = lower[:t+1]+upper[t:]
                        if np.linalg.det(x[cell[1:]]-x[cell[0]]) < 0:
                            cell[0], cell[1] = cell[1], cell[0]
                        cells.append(cell)
    body.update(nodes_m=x.tolist(), tetrahedra=cells)
    case.update(triangles=triangles)
    return case


def study(n=6, depth=4, order=3, watts=3.4777366, rises=(7., 11., 17.)):
    case = symmetric_prism(n, depth)
    result = search(n, depth, order, watts, rises, case=case)
    return audit(result, case=case)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=6)
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--watts", type=float, default=3.4777366)
    p.add_argument("--rises", type=float, nargs="+", default=[7., 11., 17.])
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
