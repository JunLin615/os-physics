"""Rational time bounds for pressure on a moving material pair beyond an offset."""
from fractions import Fraction as Q
from math import comb

import numpy as np

from .monitor_bracket import _round


def _product(a, b):
    n, m = len(a)-1, len(b)-1
    return [sum(a[i]*b[k-i]*comb(n, i)*comb(m, k-i)
                for i in range(max(0, k-m), min(k, n)+1))/comb(n+m, k)
            for k in range(n+m+1)]


def _split(a):
    b = [a]
    while len(b[-1]) > 1:
        x = b[-1]
        b.append([(i+j)/2 for i, j in zip(x, x[1:])])
    return [x[0] for x in b], [x[-1] for x in reversed(b)]


def _controls(v, ref, limit):
    def cross(i, j):
        return np.subtract(_product(v[:, i, 1], v[:, j, 2]),
                           _product(v[:, i, 2], v[:, j, 1]))
    areas = [cross(1, 2), cross(2, 0), cross(0, 1)]
    den = sum(areas)
    pressure = -sum(np.array(_product(a, v[:, j, 0])) for j, a in enumerate(areas))
    offset = sum(row[:, None]*a for row, a in zip(ref, areas))
    score = -limit**2*np.array(_product(den, den))
    for x in offset:
        score += _product(x, x)
    return (*areas, den, pressure, score)


def _bounds(polys, depth):
    # Integrals per unit normalized time. An injective conforming chart
    # has one owner except for ties along shared edges (equal values).
    candidates = []
    for p in polys:
        *areas, den, pressure, score = p
        if max(den) <= 0:
            raise ValueError("nonpositive face orientation")
        if min(den) <= 0:
            candidates.append((p, None))
            continue
        if (any(max(a) < 0 for a in areas) or max(pressure) <= 0 or max(score) <= 0):
            continue
        if all(min(a) >= 0 for a in areas) and min(pressure) >= 0 and min(score) >= 0:
            # Nonzero polynomials with nonnegative Bernstein controls
            # are positive on the open interval.
            mean = sum(pressure)/4
            candidates.append((p, (mean/max(den), mean/min(den))))
        else:
            candidates.append((p, False))
    if not candidates:
        return [Q(0)]*4
    invalid = any(result is None for _, result in candidates)
    if not invalid:
        for _, result in candidates:
            if result:
                return [Q(1), Q(1), *result]
    if depth == 0:
        if invalid:
            raise ValueError("face orientation unresolved at requested depth")
        hi = max(max(p[-2])/min(p[-3]) for p, _ in candidates)
        return [Q(0), Q(1), Q(0), hi]
    child = [list(zip(*map(_split, p))) for p, _ in candidates]
    left, right = [_bounds(parts, depth-1) for parts in zip(*child)]
    return [(a+b)/2 for a, b in zip(left, right)]


def solve(*, platen_xyz_m, faces, point_xyz_m, platen_reference_yz_m, point_reference_yz_m,
          duration_s, kn_Pa_m, pair_limit_m, depth=12):
    """Affine motion of a shoe material point and a conforming P1 platen."""
    if type(depth) is not int or not 0 <= depth <= 30:
        raise ValueError("integer depth from 0 through 30 required")
    def exact(data, shape):
        a = np.asarray(data, dtype=object)
        if a.shape != shape or any(type(x) not in (float, int) for x in a.flat):
            raise ValueError(f"expected real values of shape {shape}")
        return np.vectorize(Q, otypes=[object])(a)
    dt, kn, limit = exact([duration_s, kn_Pa_m, pair_limit_m], (3,))
    if min(dt, kn, limit) <= 0:
        raise ValueError("positive duration, normal stiffness and pair limit required")
    n = len(platen_reference_yz_m)
    ids = np.asarray(faces)
    if (ids.shape != (len(ids), 3) or not len(ids) or ids.dtype.kind not in "iu"
            or ids.min() < 0 or ids.max() >= n):
        raise ValueError("valid triangular platen faces required")
    v = exact(platen_xyz_m, (2, n, 3))-exact(point_xyz_m, (2, 3))[:, None]
    ref = exact(platen_reference_yz_m, (n, 2))-exact(point_reference_yz_m, (2,))
    polys = [_controls(v[:, f], ref[f], limit) for f in ids]
    a, b, c, d = _bounds(polys, depth)
    return dict(above_s=[_round(a*dt, -1), _round(b*dt)],
                above_Pa_s=[_round(c*dt*kn, -1), _round(d*dt*kn)])
