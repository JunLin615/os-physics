"""Force bounds across changes of sampled contact, synthetic coupon only."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import inf, nextafter, isfinite

import numpy as np

from benchmarks.replay_gap_coupled import at_gap, _apply, _rows, _defect
from os_physics import _sparse


def _floats(values):
    return list(map(Q, np.asarray(values, float).tolist()))


def _condense(k, f, b):
    """Enclose h0 = B inv(K) f and H = B inv(K) B.T by exact residuals."""
    direct = _sparse.factor(k, "detached bar")
    inverse = np.column_stack([direct(e) for e in np.eye(len(f))])
    bulk, normal = _rows(k), _rows(b)
    defect, norm = _defect(list(map(dict, bulk)), inverse)
    if defect >= 1:
        return None
    bound = norm/(1-defect)
    norms = [sum(abs(v) for _, v in row) for row in normal]

    def column(rhs):
        x = _floats(direct(rhs))
        load = _floats(rhs)
        r = [a-v for a, v in zip(load, _apply(bulk, x))]
        # One retained correction keeps residual bounds useful near lift-off.
        x = [a+v for a, v in zip(x, _floats(direct(np.array(r, float))))]
        radius = bound*max(abs(a-v) for a, v in zip(load, _apply(bulk, x)))
        return _apply(normal, x), [radius*w for w in norms]

    h, error = column(f)
    columns, radii = zip(*(column(row) for row in b.toarray()))
    return h, error, list(zip(*columns)), list(zip(*radii))


def _box(data, springs, gap, profiles, radius):
    h0, error, compliance, radii = data
    h = [x-gap for x in h0]
    # p is compression in metres, D = H diag(s), p = positive(h-Dp).
    d = [[v*s for v, s in zip(row, springs)] for row in compliance]
    e = [[v*s for v, s in zip(row, springs)] for row in radii]
    primal = max(sum(abs(x)+r for x, r in zip(row, err)) for row, err in zip(d, e))
    # Weighted transpose diag(s)^-1 D.T diag(s) = H.T diag(s).
    # Bound positive and negative row sums separately. Their maxima
    # may occur in different rows.
    def side(sign):
        return max(sum(max(sign*x+r, 0)*s for x, r, s in zip(row, err, springs))
                   for row, err in zip(zip(*compliance), zip(*radii)))

    dual = side(1)+side(-1)
    if max(primal, dual) >= 1:
        return dict(unresolved="contraction not established")

    def dot(a, b):
        return sum(x*y for x, y in zip(a, b))

    matrix = np.array(d, float)

    def witness(signs):
        g = [x-radius*dot(signs, values) for x, values in zip(h, zip(*profiles))]
        target = np.array(g, float)
        p = np.maximum(target, 0.)
        for _ in range(96):
            p = np.maximum(target-matrix @ p, 0.)
        p = _floats(p)
        residual = max(abs(v-max(x-dot(row, p), 0))+r+dot(err, p)
                       for x, v, r, row, err in zip(g, p, error, d, e))
        change = residual/(1-primal)
        certain = [v > change for v in p]
        possible = [x-dot(row, p)+r+dot(err, p)+primal*change > 0
                    for x, r, row, err in zip(g, error, d, e)]
        share = [dot(flags, springs)/sum(springs) for flags in (certain, possible)]
        force = dot(p, springs)
        delta = change*sum(springs)
        return dict(signs=list(signs), at_least_active=sum(certain), at_most_active=sum(possible),
                    weighted_active=[max(0., nextafter(float(share[0]), -inf)),
                                     min(1., nextafter(float(share[1]), inf))],
                    compression_N=[max(0., nextafter(float(force-delta), -inf)),
                                   nextafter(float(force+delta), inf)])

    # A single feasible dual vector supplies an affine minorant throughout
    # the box. Scale the nonnegative trial down against every column.
    trial = np.linalg.solve(np.eye(len(h))+matrix.T, np.array(springs, float))
    w = _floats(np.maximum(trial, 0.))
    scale = max([Q(1)]+[(v+dot(row, w)+dot(err, w))/s for v, row, err, s in
                         zip(w, zip(*d), zip(*e), springs)])
    lower = (dot(h, w)-dot(error, w)-radius*sum(abs(dot(p, w)) for p in profiles))/scale
    corners = [witness(signs) for signs in product((-1, 1), repeat=len(profiles))]
    flat = witness([1]+[0]*(len(profiles)-1))
    return dict(flat_increase=flat, primal_inf=nextafter(float(primal), inf), dual_inf=nextafter(float(dual), inf),
                compression_N=[max(0., nextafter(float(lower), -inf)),
                               max(row["compression_N"][1] for row in corners)], corners=corners)


def study(gap_m, radius_m, subdivisions=0):
    if type(subdivisions) is not int or subdivisions not in (0, 1, 2):
        raise ValueError("small dense study supports subdivision depths 0 to 2")
    if (not isfinite(gap_m) or not isfinite(radius_m) or radius_m < 0
            or Q(gap_m) < 3*Q(radius_m)):
        raise ValueError("use finite dimensions with gap >= 3 times nonnegative radius")

    def diagnostic(k, f, b, stiffness, gap, steps, *, check, profiles):
        data = _condense(k, f, b)
        if data is None:
            return dict(unresolved="detached inverse")
        return _box(data, _floats(stiffness), Q(gap), [[Q(1)]*len(stiffness), *profiles],
                    Q(radius_m))

    return dict(at_gap(gap_m, diagnostic=diagnostic, subdivisions=subdivisions),
                gap_m=gap_m, radius_m=radius_m, samples=24*4**subdivisions)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gap-m", type=float, default=2.3e-6)
    parser.add_argument("--radius-m", type=float, default=5.e-8)
    parser.add_argument("--subdivisions", type=int, default=0)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
