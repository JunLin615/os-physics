"""Self-intersection witnesses for a prescribed piecewise affine chart."""
from fractions import Fraction
from functools import lru_cache

import numpy as np


def _candidates(xyz):
    # Closed boxes, retaining even single-point contacts and flat facets.
    lo, hi = xyz.min(axis=1), xyz.max(axis=1)
    axis = np.argmax(hi.max(axis=0)-lo.min(axis=0))
    active = []
    for i in np.argsort(lo[:, axis]):
        active = [j for j in active if hi[j, axis] >= lo[i, axis]]
        for j in active:
            if np.all(lo[i] <= hi[j]) and np.all(lo[j] <= hi[i]):
                yield int(j), int(i)
        active.append(i)


def _edge_hits(source, target):
    """Extreme points of each source edge inside target, including coplanarity."""
    a, b, c = target
    u, v = b-a, c-a
    normal = np.cross(u, v)
    k = int(np.argmax(abs(normal)))
    if normal[k] == 0:
        raise ValueError("degenerate spatial triangle")
    d = (source-a) @ normal
    # The projected barycentric functions are affine even off the plane.
    x = np.cross(source-a, v)[:, k]/normal[k]
    y = np.cross(u, source-a)[:, k]/normal[k]
    bary = np.column_stack((1-x-y, x, y))
    for j in range(3):
        i = j-1
        if d[i]*d[j] > 0:
            continue
        if d[i] != d[j]:
            lo = hi = d[i]/(d[i]-d[j])
        else:
            lo, hi = Fraction(0), Fraction(1)
        for left, right in zip(bary[i], bary[j]):
            if left < right:
                lo = max(lo, left/(left-right))
            elif right < left:
                hi = min(hi, left/(left-right))
            elif left < 0:
                hi = -1
        if lo <= hi:
            for t in {lo, hi}:
                weights = np.zeros(3, dtype=object)
                weights[i], weights[j] = 1-t, t
                yield weights, (1-t)*bary[i]+t*bary[j]


def intersections(chart, xyz, tolerance_m):
    """Use exact arithmetic on the represented inputs after a box sweep."""
    @lru_cache(maxsize=None)
    def rational(i):
        return np.vectorize(Fraction, otypes=[object])(np.column_stack((xyz[i], chart[i])))

    hits = []
    for i, j in _candidates(xyz):
        first, second = rational(i), rational(j)
        worst = Fraction(float(tolerance_m))**2
        witness = None
        # Squared material distance is convex on the common point/segment/
        # polygon. Its maximum occurs at a vertex, hence on a triangle edge.
        for a, b in ((first, second), (second, first)):
            for left, right in _edge_hits(a[:, :3], b[:, :3]):
                point = left @ a
                delta = point[3:]-right @ b[:, 3:]
                distance2 = delta @ delta
                if distance2 > worst:
                    worst = distance2
                    witness = dict(faces=[i, j], xyz_m=point[:3].astype(float).tolist(),
                                   material_distance_m=float(np.linalg.norm(delta.astype(float))))
        if witness is not None:
            hits.append(witness)
    return hits
