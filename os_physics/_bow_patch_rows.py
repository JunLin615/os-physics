"""Exact centered differences of piecewise nodal rectangle means."""
from fractions import Fraction as Q
from functools import lru_cache

import numpy as np


@lru_cache(maxsize=4)
def _primitives(order):
    """Antiderivatives in ascending powers on the unit element."""
    nodes = [Q(i, order) for i in range(order+1)]
    result = []
    for node in nodes:
        coeff = [Q(1)]
        for other in nodes:
            if node != other:
                coeff = [(a-other*b)/(node-other) for a, b in
                         zip([Q(), *coeff], [*coeff, Q()], strict=True)]
        result.append([c/(i+1) for i, c in enumerate(coeff)])
    return result


def _mean(cells, order, length, center, width):
    left, right = center-width/2, center+width/2
    if not -length/2 <= left < right <= length/2:
        raise ValueError("positive interval fully on face required")
    step = length/cells
    row = [Q()]*(cells*order//2+1)
    for cell in range(cells):
        base = cell*step-length/2
        a = max(0, (left-base)/step)
        b = min(1, (right-base)/step)
        if a < b:
            moments = [(b**j-a**j)*step/width for j in range(1, order+2)]
            for i, coeff in enumerate(_primitives(order)):
                index = cell*order+i
                row[min(index, cells*order-index)] += sum(
                    c*m for c, m in zip(coeff, moments, strict=True))
    return np.array(row, object)


def top(cells, order, length, patches_m):
    """Interpret dimensions as round-trip decimals and round after differencing."""
    if type(cells) is not int or cells < 1 or type(order) is not int or order not in (1, 2, 3, 4):
        raise ValueError("positive cell count and degree 1 through 4 required")
    return top_xyz((cells,)*3, (order,)*3, length, patches_m)


def top_xyz(cells, orders, length, patches_m):
    nx, ny, nz = cells
    px, py, pz = orders
    L, d, width, height = [Q(str(x)) for x in (length, *patches_m)]
    if d <= 0:
        raise ValueError("positive separation required")
    center = _mean(nx, px, L, Q(), width)
    # Reflection symmetry makes the two outer means identical.
    outer = _mean(nx, px, L, d, width)
    y = _mean(ny, py, L, Q(), height)
    difference = (2*(center-outer)/d).astype(float)
    return np.kron(difference, np.kron(y.astype(float), np.eye(nz*pz+1)[-1]))


def temperature(grid, length, patches_m, thickness_degree, lateral_degree):
    """Return a face-mean operator for the two distinct rectangle locations."""
    L, d, width, height = [Q(str(x)) for x in (length, *patches_m)]
    if grid is None:
        x, w = np.polynomial.legendre.leggauss(lateral_degree+1)
        depth = thickness_degree+1

        def axis(i, center, span):
            points = float(2*center/L)+float(span/L)*x
            return w @ np.polynomial.legendre.legvander(points, lateral_degree)[:, ::2]/2

    else:
        from ._bow_elements import triple
        cells = triple(grid["heat_cells"])
        orders = triple(grid["heat_order"], order=True)
        depth = cells[2]*orders[2]+1

        def axis(i, center, span):
            # The first lateral mode is unity. The other even modes
            # omit the central pair and have zero whole-face mean.
            args = cells[i], orders[i], L
            local = _mean(*args, center, span)
            whole = _mean(*args, Q(), L)
            return np.r_[1., (local-whole)[:-1].astype(float)]

    y = axis(1, Q(), height)
    plane = np.stack([np.kron(axis(0, center, width), y) for center in (Q(), d)])

    return _FaceMeans(plane, depth)


class _FaceMeans:
    def __init__(self, plane, depth):
        # Only the first two vertical functions survive on the faces.
        self.rows = np.kron(plane, np.eye(2, depth))

    @staticmethod
    def pack(values):
        center, outer = values.reshape(2, 2)
        return dict(center=center.tolist(), outer=outer.tolist())

    def __call__(self, delta_K):
        return self.pack(self.rows @ delta_K)
