"""Tile the fixed patch and equilibrate each traction before combining work."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json

import numpy as np


def overlap(v, w, width):
    """Integrate shifted square overlaps exactly between all edge crossings."""
    length = Q(1, 5)
    edges = {Q(0), length}
    offsets = [a-b for a, b in zip(v, w, strict=True)]
    for d, slope in zip(offsets[:2], offsets[2:], strict=True):
        if slope:
            for edge in (-width, 0, width):
                t = (d-edge)/slope
                if 0 < t < length:
                    edges.add(t)

    def area(s):
        y, z, a, b = offsets
        return max(0, width-abs(y-s*a))*max(0, width-abs(z-s*b))

    cuts = sorted(edges)
    return sum((r-l)*(area(l)+4*area((l+r)/2)+area(r))/6 for l, r in zip(cuts, cuts[1:]))


def work(v, w, width):
    a, b = v[2:]
    c, d = w[2:]
    product = (1+a*c+b*d)**2-(1+a*a+b*b)*(1+c*c+d*d)/5
    return 2500**2*overlap(v, w, width)*product/960000


def solve(tiles=2, count=4, scale=10**9, *, spread=False):
    if any(type(i) is not int or i < 1 for i in (tiles, count, scale)) or count < 2:
        raise ValueError("positive tiles and scale with at least two slopes required")
    width = Q(1, 50*tiles)
    rays = []
    for i, j in product(range(tiles), repeat=2):
        y, z = Q(7, 100)+i*width, Q(5, 100)+j*width
        # Common slopes include every untiled trial. Spreading each tile
        # across the entire clamp loses that nesting at a fixed count.
        span = Q(1, 10)-width if spread else Q(2, 25)
        sy, sz = (y, z) if spread else (Q(7, 100), Q(5, 100))
        axis = [span*k/(count-1) for k in reversed(range(count))]
        rays.extend((y, z, 5*(sy-a), 5*(sz-b)) for a, b in product(axis, repeat=2))
    n = len(rays)
    gram = np.empty((n, n), dtype=object)
    A = np.zeros((3*tiles**2, n))
    for i, v in enumerate(rays):
        start = 3*(i//count**2)
        A[start:start+3, i] = (1, *v[2:])
        for j in range(i+1):
            gram[i, j] = gram[j, i] = work(v, rays[j], width)
    matrix = np.block([[gram.astype(float), A.T], [A, np.zeros((len(A), len(A)))]])
    rhs = np.r_[np.zeros(n), np.tile([0., 0., 1.], tiles**2)]
    proposal = np.linalg.solve(matrix, rhs)[:n]
    weights = [Q(round(float(t)*scale), scale) for t in proposal]

    def balance(start):
        ids = range(start, start+count**2)
        return [-sum(weights[i] for i in ids),
                -sum(weights[i]*rays[i][2] for i in ids),
                1-sum(weights[i]*rays[i][3] for i in ids)]

    for i in range(0, n, count**2):
        x, y, z = balance(i)
        j, k = i+count*(count-1), i+count-1
        b = (y-x*rays[i][2])/(rays[j][2]-rays[i][2])
        c = (z-x*rays[i][3])/(rays[k][3]-rays[i][3])
        weights[i] += x-b-c
        weights[j] += b
        weights[k] += c
        if any(balance(i)):
            raise ArithmeticError("traction repair failed")
    energy = weights @ gram @ weights
    if energy <= 0:
        raise ArithmeticError("nonpositive complementary work")
    return dict(tiles=tiles, count=count, spread=spread, upper_m_N=str(energy), approximate_m_N=float(energy),
                weights=[str(w) for w in weights])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tiles", type=int, default=2)
    p.add_argument("--count", type=int, default=4)
    p.add_argument("--spread", action="store_true")
    print(json.dumps(solve(**vars(p.parse_args())), allow_nan=False))
