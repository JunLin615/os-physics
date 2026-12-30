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


def _pieces(poly, cubic=False):
    for j in range(2, len(poly)):
        a, b, c = poly[0], poly[j-1], poly[j]
        area = cross(a, b, c)/2
        if area:
            centre = tuple((x+y+z)/3 for x, y, z in zip(a, b, c, strict=True))
            if not cubic:
                yield area, centre
                continue
            # Exact through degree three at the centroid and permutations
            # of barycentric (3/5,1/5,1/5). All cancellation stays rational.
            yield -area*27/48, centre
            for vertex in (a, b, c):
                yield area*25/48, tuple((2*x+3*y)/5 for x, y in zip(vertex, centre, strict=True))


def _exact(point):
    return np.array([Fraction(float(x)) for x in point], dtype=object)


def _profile(data):
    if not isinstance(data, dict) or set(data) != {"u", "v", "values"}:
        raise ValueError("response_uv requires u, v and values")
    axes = []
    for key in ("u", "v"):
        axis = np.asarray(data[key], float)
        if (axis.ndim != 1 or len(axis) < 2 or axis[0] != 0 or axis[-1] != 1
                or not np.all(np.diff(axis) > 0)):
            raise ValueError("response_uv knots must increase from zero to one")
        axes.append(_exact(axis))
    u, v = axes
    values = _array(data["values"], (len(u), len(v)), "response_uv values")
    if values.min() < 0 or values.max() <= 0:
        raise ValueError("require nonnegative response with positive integral")
    return u, v, np.array([_exact(row) for row in values])


def _weighted(poly, profile):
    if profile is None:
        yield from _pieces(poly)
        return
    u, v, values = profile
    for i, b in enumerate(u[1:]):
        a = u[i]
        for j, d in enumerate(v[1:]):
            c = v[j]
            cell = clip(poly, [(a, c), (b, c), (b, d), (a, d)])
            for measure, (x, y) in _pieces(cell, cubic=True):
                t, s = (x-a)/(b-a), (y-c)/(d-c)
                left = (1-s)*values[i, j]+s*values[i, j+1]
                right = (1-s)*values[i+1, j]+s*values[i+1, j+1]
                yield measure*((1-t)*left+t*right), (x, y)


def patch_probe(patch_m, tolerance_m, nodes_m, faces, *, response_uv=None):
    """The origin and its two adjacent corners define a parallelogram."""
    profile = _profile(response_uv) if response_uv is not None else None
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
        area = sum(part for part, _ in _pieces(poly))
        if not area:
            continue
        for measure, centre in _weighted(poly, profile):
            for i, node in enumerate(face):
                weights[node] += measure*cross(triangle[i-2], triangle[i-1], centre)/twice
        for prior, other, _ in pieces:
            if any(_pieces(clip(poly, other))):
                overlaps.append([prior, index])
        pieces.append((index, poly, area))
        covered += area
    candidates = []
    if covered == 1 and not overlaps:
        total = sum(weights.values())
        if total <= 0 or min(weights.values()) < 0:
            raise ArithmeticError("invalid integrated probe response")
        ids = sorted(i for i in weights if weights[i])
        candidates.append(dict(vertices=ids, weights=[float(weights[i]/total) for i in ids]))
    coverage = dict(area_m2=area_m2, summed_fraction=float(covered), overlapping_faces=overlaps,
                    complete=bool(candidates),
                    pieces=[dict(triangle=i, fraction=float(a)) for i, _, a in pieces])
    row = dict(patch_m=patch.tolist(), coverage=coverage, candidates=candidates)
    if profile is not None:
        row["response_uv"] = {key: np.asarray(value, float).tolist()
                              for key, value in response_uv.items()}
    return row
