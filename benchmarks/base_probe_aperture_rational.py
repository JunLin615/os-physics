"""Rational cubic spline observations on the common z-translation path."""
from fractions import Fraction as Q
import json
from math import prod

import numpy as np

from .base_probe_aperture_reflect import basis, paths, reflection, sensor
from .base_probe_gate_holdout import request
from .base_probe_witness import CASES


def cubic(knots, z):
    """Cox-de Boor recursion with repeated open knots, z in mm."""
    z = Q(z)
    if not 0 <= z <= 100:
        raise ValueError("z outside the tip")
    if z == 100:
        return np.array([Q()]*6+[Q(1)], object)
    t = [Q(0)]*4+list(map(Q, knots))+[Q(100)]*4
    v = [Q(int(a <= z < b)) for a, b in zip(t, t[1:])]
    for degree in range(1, 4):
        result = []
        for i in range(len(v)-1):
            a, b = t[i], t[i+degree]
            c, d = t[i+1], t[i+degree+1]
            left = (z-a)*v[i]/(b-a) if a < b else Q()
            right = (d-z)*v[i+1]/(d-c) if c < d else Q()
            result.append(left+right)
        v = result
    return np.array(v, object)


def mean(knots, z):
    a, b = Q(z)-2, Q(z)+2
    knots = list(map(Q, knots))
    edges = sorted({a, b, *(x for x in knots if a < x < b)})
    return sum((hi-lo)*(cubic(knots, lo)+4*cubic(knots, (lo+hi)/2)+cubic(knots, hi))/24
               for lo, hi in zip(edges, edges[1:]))


def horizontal(y):
    # Only the right element is sampled on this path.
    t = Q(3)*(y-50)/50
    coeff = [prod((t-i)/(j-i) for i in range(4) if i != j) for j in range(4)]
    return np.array([Q()]*3+coeff, object)


def inverse():
    # Inverse of quartic Bernstein evaluation on 0, 1/4, 1/2, 3/4, 1.
    return np.array([[36, 0, 0, 0, 0], [-39, 144, -108, 48, -9],
                     [26, -128, 240, -128, 26], [-9, 48, -108, 144, -39],
                     [0, 0, 0, 0, 36]], object)*Q(1, 36)


def exact(knots, segments, reflected=False):
    """Exact transverse controls. Both sensors share y = 89 mm."""
    knots = list(map(Q, knots))
    y = horizontal(89)
    area = (horizontal(87)+4*y+horizontal(91))/6

    def evaluate(shift):
        z = [Q(CASES[name][1][1])+shift for name in ("A", "B")]
        if reflected:
            z = [100-c for c in z]
        return (np.kron(area, sum(mean(knots, c) for c in z))
                -np.kron(y, sum(cubic(knots, c) for c in z)))

    rows = []
    for a, b in segments:
        step = (Q(b)-Q(a))/4
        values = inverse() @ np.stack([evaluate(Q(a)+i*step) for i in range(5)])
        rows.extend((values, np.diff(values, axis=0)/step))
    return np.vstack(rows)


def expand(axis, rows):
    x = np.zeros(12)
    x[-1] = 1.
    return np.kron(np.kron(axis, x), rows.astype(float))


def study(knots=(25, 50, 50)):
    mirror = tuple(100-k for k in knots[::-1])
    segments = paths([*knots, *mirror])
    axis = np.array(request(False)["relative_probes"]["side"]["axis"])
    a, b = exact(knots, segments), exact(mirror, segments, True)
    if not np.array_equal(a.reshape(-1, 7), b.reshape(-1, 7)[:, ::-1]):
        raise ArithmeticError("rational reflection mismatch")
    order, signs = reflection(12, 7, 7)
    expected = expand(axis, a)
    reflected = expand(axis*[1., 1., -1.], b)
    measured = sensor(basis(knots), axis, segments, False)
    control = sensor(basis(mirror), axis, segments, True)

    def errors(row):
        diff = abs(row-expected).reshape(len(segments), 9, -1)
        ref = abs(expected).reshape(diff.shape)
        return dict(values=float(diff[:, :5].max()/ref[:, :5].max()),
                    slopes=float(diff[:, 5:].max()/ref[:, 5:].max()))

    return dict(knots_mm=knots, exact_match=True,
                rounded_mirror=errors(reflected[:, order]*signs),
                original=errors(measured), mirrored=errors(control[:, order]*signs))


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
