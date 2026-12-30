"""Bracket last contact on the coupon, separating sample coverage and rounding."""
import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from math import inf, nextafter, ulp

import numpy as np

from benchmarks.replay_gap_coupled import _apply, _rows
from benchmarks.replay_gap_energy import coercivity, _upper_root
from benchmarks.replay_gap_patch import audit
from os_physics import _sparse, _stops
from os_physics.contact_range import contact_range


def form(point):
    """Exact partition of unity using two stored barycentric coordinates."""
    a, b = map(Q, point.tolist()[:2])
    c = 1-a-b
    if min(a, b, c) < 0:
        raise ValueError("outside triangle")
    return [x*(2*x-1) for x in (a, b, c)]+[4*x*y for x, y in combinations((a, b, c), 2)]


def detach(k, f, t):
    selected = _rows(t.T)
    if not all(len(row) == 1 and row[0][1] == 1 for row in selected):
        raise ValueError("expected Cartesian free coordinates")
    free = [row[0][0] for row in selected]
    base = k[free][:, free]
    lam = coercivity(base)
    if lam is None:
        return None
    solve = _sparse.factor(base, "free bar")
    rows = _rows(base)
    rhs = list(map(Q, f[free].tolist()))
    u = list(map(Q, solve(f[free]).tolist()))
    for step in range(3):
        residual = [x-y for x, y in zip(rhs, _apply(rows, u))]
        if step < 2:
            correction = solve(np.array(residual, float))
            u = [x+Q(y) for x, y in zip(u, correction.tolist())]
    full = [Q(0)]*len(f)
    for i, x in zip(free, u):
        full[i] = x
    return full, Q(_upper_root(sum(x*x for x in residual)/lam**2))


def offsets(value, error):
    unit = Q(ulp(2.4e-6))
    center = value-Q(2.4e-6)
    return [nextafter(float((center-error)/unit), -inf),
            nextafter(float((center+error)/unit), inf)]


def study(depths):
    result = {}

    def capture(k, f, t, x, cells, edges, faces, spring):
        solution = detach(k, f, t)
        if solution is None:
            result["unresolved"] = "stored coercivity"
            return
        u, error = solution
        projection = [(3*a+4*b)/5 for a, b in zip(u[::3], u[1::3])]
        traces = [[projection[i] for i in face] for face in faces]
        peak = max(contact_range(row, 0)[1] for row in traces)
        radius = Q(5, 3)*error
        result["full_face_ulp"] = offsets(peak, radius)
        result["samples"] = []
        for depth in depths:
            group = dict(faces=[list(map(int, face[:3])) for face in faces], normal=[3, 4, 0],
                         stiffness_N_m3=spring, gap_m=0., subdivisions=depth)
            matrix = _stops._samples([group], x, cells, edges, len(u))[0]
            rows = _rows(matrix)
            shapes = [form(point) for point, _ in _stops._integration(depth)]
            sampled = max(sum(s*v for s, v in zip(shape, row))
                          for shape in shapes for row in traces)
            actual = max(_apply(rows, u))
            norm = max(sum(abs(v) for _, v in row) for row in rows)
            result["samples"].append(dict(depth=depth, count=len(rows),
                consistent_ulp=offsets(sampled, radius), stored_ulp=offsets(actual, norm*error)))

    audit(0, 0, geometry=capture)
    return result or dict(unresolved="assembly unavailable")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depths", type=int, nargs="+", default=[0, 1, 2, 3])
    print(json.dumps(study(parser.parse_args().depths), allow_nan=False))
