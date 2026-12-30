"""Planar parallelogram means with rational clipping of projected exterior faces."""
from collections import defaultdict
from fractions import Fraction
from math import sqrt

import numpy as np

from .frame import _array


def cross(a, b, p):
    return (b[0]-a[0])*(p[1]-a[1])-(b[1]-a[1])*(p[0]-a[0])


def clip(poly, boundary):
    """Clip a convex polygon against a counterclockwise polygon."""
    for i, b in enumerate(boundary):
        a = boundary[i-1]
        if not poly or a == b:
            continue
        result = []
        for j, q in enumerate(poly):
            p = poly[j-1]
            left, right = cross(a, b, p), cross(a, b, q)
            if left*right < 0:
                f = left/(left-right)
                result.append(tuple(x+f*(y-x) for x, y in zip(p, q, strict=True)))
            if right >= 0:
                result.append(q)
        poly = result
    return poly


def _pieces(poly):
    for j in range(2, len(poly)):
        a, b, c = poly[0], poly[j-1], poly[j]
        area = cross(a, b, c)/2
        if area:
            yield area, tuple((x+y+z)/3 for x, y, z in zip(a, b, c, strict=True))


def _exact(point):
    return np.array([Fraction(float(x)) for x in point], dtype=object)


def patch_probe(patch_m, tolerance_m, nodes_m, faces):
    """The origin and its two adjacent corners define a uniform parallelogram."""
    patch = _array(patch_m, (3, 3), "patch_m")
    tolerance = Fraction(float(_array(tolerance_m, (), "tolerance_m")))
    origin, b, c = map(_exact, patch)
    u, v = b-origin, c-origin
    uu, uv, vv = u @ u, u @ v, v @ v
    det = uu*vv-uv*uv
    if det <= 0 or tolerance < 0:
        raise ValueError("patch needs positive area and nonnegative tolerance")
    area_m2 = sqrt(float(det))
    if not 0 < area_m2 < np.inf:
        raise ValueError("patch area out of range")
    normal = np.array([u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]])
    projected = {}
    for node in {i for face in faces for i in face}:
        d = _exact(nodes_m[node])-origin
        if (d @ normal)**2 <= tolerance**2*det:
            du, dv = d @ u, d @ v
            projected[node] = ((vv*du-uv*dv)/det, (uu*dv-uv*du)/det)
    square = [(0, 0), (1, 0), (1, 1), (0, 1)]
    weights = defaultdict(Fraction)
    covered = Fraction()
    pieces, overlaps = [], []
    for index, face in enumerate(faces):
        if any(i not in projected for i in face):
            continue
        triangle = [projected[i] for i in face]
        twice = cross(*triangle)
        if not twice:
            continue
        poly = clip(triangle if twice > 0 else triangle[::-1], square)
        # Integrate affine barycentric coordinates by triangle centroids.
        area = Fraction()
        for measure, centre in _pieces(poly):
            area += measure
            for i, node in enumerate(face):
                weights[node] += measure*cross(triangle[i-2], triangle[i-1], centre)/twice
        if not area:
            continue
        for prior, other, _ in pieces:
            if any(_pieces(clip(poly, other))):
                overlaps.append([prior, index])
        pieces.append((index, poly, area))
        covered += area
    candidates = []
    if covered == 1 and not overlaps:
        ids = sorted(weights)
        candidates.append(dict(vertices=ids, weights=[float(weights[i]) for i in ids]))
    coverage = dict(area_m2=area_m2, summed_fraction=float(covered), overlapping_faces=overlaps,
                    complete=bool(candidates),
                    pieces=[dict(triangle=i, fraction=float(a)) for i, _, a in pieces])
    return dict(patch_m=patch.tolist(), coverage=coverage, candidates=candidates)
