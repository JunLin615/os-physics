"""Enclose patch assembly differences by independent rational polynomial integration."""
from fractions import Fraction as Q
from itertools import product
from math import comb, lcm

import numpy as np
from scipy.sparse import csr_matrix

from .base_probe_gap import upward


def line(p, length, clamped=False):
    """Shifted Legendre polynomials on [0,1] in ascending monomials."""
    polys = [[(-1)**(n-j)*comb(n, j)*comb(n+j, j) for j in range(n+1)] for n in range(p+1)]
    if clamped:
        polys = [[x+y for x, y in zip(a+[0], b, strict=True)] for a, b in zip(polys, polys[1:])]
    deriv = [[i*c for i, c in enumerate(row) if i] for row in polys]

    def integral(a, b):
        return sum((Q(x*y, i+j+1) for i, x in enumerate(a) for j, y in enumerate(b)), Q())

    terms = {}
    for dx, dy in product(range(2), repeat=2):
        entries = {}
        for i, a in enumerate(deriv if dx else polys):
            for j, b in enumerate(deriv if dy else polys):
                value = length**(1-dx-dy)*integral(a, b)
                if value:
                    entries[i, j] = value
        terms[dx, dy] = entries
    return terms, polys


def mean(poly, a, b):
    return sum(Q(c, i+1)*(b**(i+1)-a**(i+1)) for i, c in enumerate(poly))/(b-a)


def forms(p):
    """Common denominator and sparse integer numerators in component, x, y, z order."""
    if type(p) is not int or not 1 <= p <= 7:
        raise ValueError("degrees one through seven only")
    x, px = line(2*p, Q(1, 5), True)
    t, pt = line(p, Q(1, 10))
    d, e = [lcm(*(q.denominator for block in line.values() for q in block.values()))
            for line in (x, t)]
    scale = d*e**2
    n = p+1
    block = 2*p*n*n

    def gram(i, j):
        axes = []
        for axis, (group, denom, stride) in enumerate(((x, d, n*n), (t, e, n), (t, e, 1))):
            axes.append([(a*stride, b*stride, int(value*denom))
                         for (a, b), value in group[axis == i, axis == j].items()])
        for (a, b, h), (c, d1, k), (u, v, r) in product(*axes):
            yield a+c+u, b+d1+v, h*k*r

    mass, stiff, read, loads = {}, {}, {}, {}

    def add(matrix, i, j, values, strength):
        for a, b, value in values:
            key = i*block+a, j*block+b
            matrix[key] = matrix.get(key, 0)+strength*value

    for i in range(3):
        add(mass, i, i, gram(None, None), 1200)
        for j in range(3):
            add(stiff, i, i, gram(j, j), 480000)
            add(stiff, i, j, gram(i, j), 480000)
            add(stiff, i, j, gram(j, i), 480000)
    # Exact +z direction, without trigonometric evaluation.
    add(stiff, 2, 2, gram(2, 2), 480)
    y = [mean(f, Q(7, 10), Q(9, 10)) for f in pt]
    z = [mean(f, Q(1, 2), Q(7, 10)) for f in pt]
    for axis in (1, 2):
        loads[axis-1, axis*block] = Q(12, 5)
        for index, (u, v, w) in enumerate(product(px, y, z)):
            read[axis-1, axis*block+index] = sum(u)*v*w
    return dict(mass=(mass, scale), stiffness=(stiff, scale), read=(read, 1), loads=(loads, 1))


def assembly_box(p, system):
    """Absolute entrywise radii around stored arrays, including any extra entries."""
    out = {}
    for key, (values, denom) in forms(p).items():
        stored = system[key]
        radius = abs(stored)
        for (i, j), value in values.items():
            radius[i, j] = upward(abs(Q(value, denom)-Q(float(stored[i, j]))))
        out[key] = csr_matrix(radius, dtype=np.longdouble)
    if not np.max(out["mass"].sum(axis=1)) < 5e-15:
        raise ArithmeticError("mass perturbation exceeds chain factor allowance")
    return out


def ideal_quadratic(form, vector):
    """Contract an exact integer matrix with an exact stored column."""
    from .base_probe_rayleigh import integers

    values, scale = form
    x, d = integers(vector)
    return Q(sum(q*x[i]*x[j] for (i, j), q in values.items()), scale*d*d)


def shifts(p, system, data):
    from .base_probe_rayleigh import quadratic

    ideal = forms(p)
    k, m = (quadratic(system[key]) for key in ("stiffness", "mass"))
    rows = []
    for v, lam in zip(data[f"vectors_{p}"][:, :2].T, data[f"square_{p}"][:2], strict=True):
        q = k(v)/m(v)
        exact = ideal_quadratic(ideal["stiffness"], v)/ideal_quadratic(ideal["mass"], v)
        rows.append(dict(ideal_minus_stored_quotient_per_s2=float(exact-q),
                         stored_quotient_minus_report_per_s2=float(q-Q(float(lam)))))
    return rows


if __name__ == "__main__":
    import argparse
    import json

    from .base_probe_reversal import patch_system

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    args = parser.parse_args()
    with np.load(args.archive, allow_pickle=False) as data:
        for p in (5, 7):
            print(json.dumps(dict(degree=p, modes=shifts(p, patch_system(p), data)),
                             allow_nan=False), flush=True)
