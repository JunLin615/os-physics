"""Piecewise Bernstein representation for translated surface exposures."""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb

import numpy as np

from .base_probe_patch import _exact, _hull, _pieces, _weighted, clip, cross
from .frame import _array


def _events(triangle, step, axes):
    """Topology can change when a vertex hits an opposite edge."""
    for i, vertex in enumerate(triangle):
        for axis, knots in enumerate(axes):
            if step[axis]:
                for knot in knots:
                    t = (vertex[axis]-knot)/step[axis]
                    other = vertex[1-axis]-t*step[1-axis]
                    if 0 < t < 1 and 0 <= other <= 1:
                        yield t
        a, b = triangle[i-1], vertex
        slope = cross(a, b, step)-cross(a, b, (0, 0))
        if slope:
            for corner in product(*axes):
                t = -cross(a, b, corner)/slope
                if 0 < t < 1:
                    point = corner+t*step
                    if all(min(x, y) <= z <= max(x, y)
                           for x, y, z in zip(a, b, point, strict=True)):
                        yield t


@cache
def _inverse(n):
    """Exact interpolation from j/n to Bernstein controls."""
    x = [Fraction(j, n) for j in range(n+1)]
    matrix = np.array([[comb(n, k)*t**k*(1-t)**(n-k) for k in range(n+1)] for t in x])
    inverse = np.eye(n+1, dtype=int).astype(object)
    for j in range(n+1):
        pivot = matrix[j, j]
        matrix[j] /= pivot
        inverse[j] /= pivot
        for i in range(n+1):
            if i != j:
                inverse[i] -= matrix[i, j]*inverse[j]
                matrix[i] -= matrix[i, j]*matrix[j]
    return inverse


def sweep(projected, faces, square, profile, sweep_uv, bounded):
    """Clip the entire path first, retaining jumps across nonmatching faces."""
    step = _exact(_array(sweep_uv, (2,), "sweep_uv"))
    square = [tuple(map(Fraction, p)) for p in square]
    hull = _hull(square+[tuple(p+step) for p in square])
    axes = ([0, 1], [0, 1]) if profile is None else profile[:2]
    knots = {Fraction(0), Fraction(1)}
    touched, pieces = [], []
    for face in faces:
        if any(i not in projected for i in face):
            continue
        triangle = [projected[i] for i in face]
        twice = cross(*triangle)
        if not twice:
            continue
        if twice < 0:
            face, triangle, twice = face[::-1], triangle[::-1], -twice
        poly = clip(triangle, hull)
        if not any(_pieces(poly)):
            continue
        if any(any(_pieces(clip(poly, prior))) for prior in pieces):
            raise ValueError("overlapping projected faces in sweep")
        pieces.append(poly)
        touched.append((face, triangle, twice))
        knots.update(_events(triangle, step, axes))
    if sum(a for poly in pieces for a, _ in _pieces(poly)) != sum(a for a, _ in _pieces(hull)):
        raise ValueError("incomplete projected coverage in sweep")
    vertices = sorted({i for face, _, _ in touched for i in face})

    def row(t):
        weights = defaultdict(Fraction)
        basis = defaultdict(lambda: defaultdict(Fraction))
        for face, tri, twice in touched:
            local = [tuple(p-t*step) for p in tri]
            for area, center, density in _weighted(clip(local, square), profile):
                response = 1 if profile is None else sum(
                    profile[2][key]*value for key, value in density.items())
                for i, node in enumerate(face):
                    shape = area*cross(local[i-2], local[i-1], center)/twice
                    weights[node] += response*shape
                    if bounded:
                        for key, factor in density.items():
                            basis[key][node] += factor*shape
        mass = sum(weights.values())
        if mass <= 0 or min(weights.values()) < 0:
            raise ArithmeticError("invalid swept weights")
        values = [weights[node]/mass for node in vertices]
        for key in sorted(basis):
            total = sum(basis[key].values())
            if total <= 0 or min(basis[key].values()) < 0:
                raise ArithmeticError("invalid swept profile weights")
            values.extend(basis[key][node]/total for node in vertices)
        return values

    n = 3 if profile is None else 5
    cuts = sorted(knots)
    controls = []
    start = row(cuts[0])
    for a, b in zip(cuts[:-1], cuts[1:], strict=True):
        values = [start]+[row(a+(b-a)*j/n) for j in range(1, n+1)]
        controls.append(_inverse(n) @ np.asarray(values))
        start = values[-1]
    weights = np.array(controls, float)
    if not np.isfinite(weights).all():
        raise ArithmeticError("nonfinite sweep controls")
    result = dict(vertices=vertices, weight_controls=weights[:, :, :len(vertices)].tolist(),
                  sweep_uv=step.astype(float).tolist(), degree=n, cuts=[str(x) for x in cuts])
    if bounded:
        result["response_weight_controls"] = weights[:, :, len(vertices):].reshape(
            len(controls), n+1, profile[2].size, len(vertices)).tolist()
    return result


def readings(path, phi, axis, means, initial):
    modes = phi.reshape(-1, 3, means.shape[1])[path["vertices"]]
    nodal = np.einsum("j,ijk->ik", axis, modes)
    controls = np.asarray(path["weight_controls"]) @ (nodal @ means.T)+initial
    if not np.isfinite(controls).all():
        raise ArithmeticError("nonfinite sweep prediction")
    path["controls_m"] = controls.tolist()
    path["range_m"] = np.stack((controls.min((0, 1)), controls.max((0, 1))), axis=-1).tolist()


def functionals(path, profile=False):
    """Enclose both readings and a direct endpoint contrast."""
    if profile:
        controls = np.asarray(path["response_weight_controls"])
        rows = controls.reshape(-1, *controls.shape[-2:])
        points = [dict(vertices=path["vertices"], weights=w) for row in rows for w in row]
        points.extend(dict(vertices=path["vertices"], weights=w, difference=True)
                      for w in rows[-1]-rows[0])
        return points
    starts = path["weight_controls"][0][0]
    ends = path["weight_controls"][-1][-1]
    unique = dict.fromkeys(tuple(w) for piece in path["weight_controls"] for w in piece)
    points = [dict(vertices=path["vertices"], weights=w) for w in unique]
    points.append(dict(vertices=path["vertices"], weights=np.subtract(ends, starts), difference=True))
    return points


def envelope(delays, samples, curvature, extra, profile=None):
    from .base_probe_calibration import _mode_pair, extrema

    if profile is not None:
        table, basis = profile
        masses = [Fraction(p["fraction"]) for p in basis]
        lower, upper = [[m*Fraction(x) for m, x in zip(
            masses, np.asarray(table[key], float).ravel(), strict=True)] for key in ("lower", "upper")]

    def optimize(values, index):
        # Each row carries a single Bernstein control, clock cell and
        # gate. Optimize one table on the *difference* at the endpoints.
        rows = values.reshape(-1, len(masses), *values.shape[-2:]).transpose(0, 2, 3, 1)
        return np.array([extrema(row, lower, upper)[index]
                         for row in rows.reshape(-1, len(masses))]).reshape(rows.shape[:-1])

    def ranges(pairs, bounds):
        if any(p is None for p in pairs):
            return dict(status="inconsistent tail bounds")
        low, high = np.asarray(pairs).transpose(1, 0, 2, 3)
        if len(delays) > 1:
            margin = np.diff(delays)[None, :, None]**2*bounds[:, None, :]/8
            # Keep both ends of each delay chord until after the profile
            # optimization so all response knots see the same delay.
            low = np.concatenate((low[:, :-1]-margin, low[:, 1:]-margin), axis=1)
            high = np.concatenate((high[:, :-1]+margin, high[:, 1:]+margin), axis=1)
        if not np.isfinite((low, high)).all():
            raise ArithmeticError("nonfinite sweep envelope")
        if profile is not None:
            low, high = optimize(low, 0), optimize(high, 1)
        intervals = np.stack((low.min(1), high.max(1)), axis=-1)
        return dict(status="bounded", endpoint_change_m=intervals[-1].tolist(),
                    range_m=np.stack((intervals[:-1, :, 0].min(0),
                                      intervals[:-1, :, 1].max(0)), axis=-1).tolist())

    result = dict(delay_knots_s=delays.tolist(),
                  retained=ranges([[p["predicted_m"]]*2 for p in samples], np.asarray(curvature)))
    if extra:
        result["all_modes"] = ranges([_mode_pair(p) for p in samples], np.add(curvature, extra))
    return result
