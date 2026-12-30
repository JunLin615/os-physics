"""Rational enclosure of positive penetration on a prescribed Ritz face."""
from fractions import Fraction as Q
from itertools import product
from math import comb

import numpy as np

from .elastic_roundoff import _number


def _basis(n):
    """Cubic Bernstein coefficients of each trace function on each uniform cell."""
    powers = ((1, 0, 0, 0), (-1, 1, -6, 10), (0, 0, 6, -30), (0, 0, 0, 20))
    rows = []
    for i in range(n):
        # Substitute x=(i+t)/n, then convert t powers to Bernstein form.
        shift = np.array([[Q(comb(j, k)*i**(j-k), n**j) if k <= j else Q()
                           for j in range(4)] for k in range(4)])
        change = np.array([[Q(comb(j, k), comb(3, k)) for k in range(4)]
                           for j in range(4)])
        rows.append(change @ shift @ powers)
    return rows


_GRAM = np.array([[Q(comb(3, i)*comb(3, j), 7*comb(6, i+j)) for j in range(4)]
                  for i in range(4)])
# Split an existing Bernstein polynomial, independent of the Ritz basis.
_LEFT = np.array([[Q(comb(i, j), 2**i) for j in range(4)] for i in range(4)])
_RIGHT = _LEFT[::-1, ::-1]


def _integrals(c, depth):
    """Brackets for mean indicator, positive part and its square."""
    if np.max(c) <= 0:
        return np.full((3, 2), Q())
    mean = c.sum()/16
    if np.min(c) >= 0:
        # A nonzero polynomial with nonnegative controls is positive a.e.
        square = ((_GRAM @ c @ _GRAM)*c).sum()
        return np.array([[Q(1)]*2, [mean]*2, [square]*2])
    if depth:
        children = (_integrals(a @ c @ b.T, depth-1)
                    for a, b in product((_LEFT, _RIGHT), repeat=2))
        return sum(children)/4
    # Jensen both on the polynomial and on its Bernstein control values.
    positive = np.maximum(c, Q())
    low = max(Q(), mean)
    return np.array([[Q(), Q(1)], [low, positive.sum()/16],
                     [low**2, (positive**2).sum()/16]])


def _setup(width_m, stiffness_N_m3, pixels, end_m, gap_m, direction, depth):
    width, k, gap = map(_number, (width_m, stiffness_N_m3, gap_m))
    if (width <= 0 or k <= 0 or type(pixels) is not int or pixels < 1
            or type(direction) is not int or direction not in (-1, 1)
            or type(depth) is not int or depth < 0):
        raise ValueError("positive width, stiffness and pixels, signed direction and nonnegative depth required")
    u = np.asarray([list(map(_number, row)) for row in end_m], dtype=object)
    if u.shape not in ((2, 2), (3, 3), (4, 4)):
        raise ValueError("expected square linear through cubic trace")
    basis = [a[:, :len(u)] for a in _basis(pixels)]
    return width, k, gap, u, basis


def evaluate(width_m, stiffness_N_m3, pixels, end_m, gap_m, *, direction=1, depth=0):
    """Compare mean-penetration pixels with the distributed law at fixed displacement."""
    width, k, gap, u, basis = _setup(width_m, stiffness_N_m3, pixels, end_m, gap_m,
                                      direction, depth)
    total = np.full((3, 2), Q())
    force = energy = Q()
    for a, b in product(basis, repeat=2):
        c = direction*(a @ u @ b.T)-gap
        mean = max(Q(), c.sum()/16)
        force += mean
        energy += mean**2
        total += _integrals(c, depth)
    area = width**2/pixels**2
    return dict(area_m2=tuple(area*total[0]), force_N=tuple(k*area*total[1]),
                energy_J=tuple(k*area*total[2]/2), pixel_force_N=k*area*force,
                pixel_energy_J=k*area*energy/2)


def _weighted(a, b, c, depth):
    """Mean positive penetration times each trace function."""
    if np.max(c) <= 0:
        zero = np.full((a.shape[1], b.shape[1]), Q())
        return zero, zero
    if np.min(c) >= 0:
        exact = a.T @ _GRAM @ c @ _GRAM @ b
        return exact, exact
    if depth:
        children = [_weighted(x @ a, y @ b, x @ c @ y.T, depth-1)
                    for x, y in product((_LEFT, _RIGHT), repeat=2)]
        return tuple(sum(rows)/4 for rows in zip(*children))
    # On a mixed leaf, bracket each separable weight by its
    # coefficient hull. The penetration measure is nonnegative.
    lo, hi = _integrals(c, 0)[1]
    products = np.stack([np.outer(x, y)*p for x in (a.min(axis=0), a.max(axis=0))
                         for y in (b.min(axis=0), b.max(axis=0)) for p in (lo, hi)])
    return products.min(axis=0), products.max(axis=0)


def generalized(width_m, stiffness_N_m3, pixels, end_m, gap_m, *, direction=1, depth=0):
    """Signed generalized internal forces in trace coefficient order (N)."""
    width, k, gap, u, basis = _setup(width_m, stiffness_N_m3, pixels, end_m, gap_m,
                                      direction, depth)
    lo, hi = np.full_like(u, Q()), np.full_like(u, Q())
    for a, b in product(basis, repeat=2):
        lower, upper = _weighted(a, b, direction*(a @ u @ b.T)-gap, depth)
        lo += lower
        hi += upper
    factor = k*width**2/pixels**2
    if direction < 0:
        lo, hi = -hi, -lo
    return tuple(zip((factor*lo).flat, (factor*hi).flat))


def pressure_budget(stiffness_N_m, residual_N, area_m2, spring_N_m3):
    """Enclose a single face resultant change from a residual box."""
    from .elastic_roundoff import _solve, _dot
    from math import isqrt

    matrix = tuple(tuple(map(_number, row)) for row in stiffness_N_m)
    box = tuple(tuple(map(_number, row)) for row in residual_N)
    n = len(box)
    area, k = map(_number, (area_m2, spring_N_m3))
    if (not n or len(matrix) != n or any(len(row) != n for row in matrix)
            or matrix != tuple(zip(*matrix)) or min(area, k) <= 0
            or any(len(row) != 2 or row[0] > row[1] for row in box)):
        raise ValueError("symmetric stiffness, ordered force intervals and positive area and stiffness required")
    inverse = _solve(matrix, np.eye(n, dtype=int).tolist())
    mid = [(a+b)/2 for a, b in box]
    radius = [(b-a)/2 for a, b in box]
    correction = [_dot(row, mid) for row in inverse]
    norm2 = _dot(mid, correction) + 2*_dot(radius, map(abs, correction))
    norm2 += _dot(radius, (_dot(map(abs, row), radius) for row in inverse))
    limit = area*k*norm2/4
    scale = 1 << 120
    root = isqrt(int(limit*scale**2))
    return dict(dual_norm_squared_upper_J=norm2,
                radius_N=Q(root+(root*root < limit*scale**2), scale))
