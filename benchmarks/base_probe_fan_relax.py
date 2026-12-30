"""Reduce fan complementary work with self-equilibrated polynomial stresses."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
import json

from .base_probe_airy import reduction
from .base_probe_fan import fan
from .base_probe_ritz_integrals import patch_rational


def quadrature(n):
    """Rational integrals of the Lagrange basis at n+1 equidistant nodes."""
    for i in range(n+1):
        poly = [Q(1)]
        for j in range(n+1):
            if j != i:
                poly = [(n*a-j*b)/(i-j) for a, b in zip([Q(0)]+poly, poly+[Q(0)])]
        yield Q(i, n), sum(c/(k+1) for k, c in enumerate(poly))


def moments(rays, weights, order):
    # With degree order-1 indices, each potential adds at most 8 degrees
    # before two derivatives. Every projected term has degree <= 3*order+3.
    n = 3*order+3
    p = order+3
    stress = [[defaultdict(int) for _ in range(3)] for _ in range(3)]
    for t, w in quadrature(n):
        x = [Q(1), 1-2*t]
        for i in range(1, p):
            x.append(((2*i+1)*x[1]*x[-1]-i*x[-2])/(i+1))
        y = {a: patch_rational(p, Q(2, 5)-4*a*t, Q(4, 5)-4*a*t) for a in {a for a, _ in rays}}
        z = {b: patch_rational(p, -4*b*t, Q(2, 5)-4*b*t) for b in {b for _, b in rays}}
        # Average transverse Legendre factors first. Patch/face area=1/25.
        for j, k in product(range(p+1), repeat=2):
            sums = defaultdict(int)
            for (a, b), c in zip(rays, weights, strict=True):
                v = (1, a, b)
                value = c*y[a][j]*z[b][k]
                for r in range(3):
                    for s in range(r+1):
                        sums[r, s] += value*v[r]*v[s]
            for i in range(min(p, n-j-k)+1):
                term = w*100*x[i]*(2*i+1)*(2*j+1)*(2*k+1)
                for (r, s), value in sums.items():
                    stress[r][s][i, j, k, 0] += term*value
    for r in range(3):
        for s in range(r):
            stress[s][r] = stress[r][s]
    return stress


def relax(count, order, component, *, _basis=None):
    initial, rays, weights = fan(count, component=component)
    basis = reduction(order, 1, coupled=True) if _basis is None else _basis
    correction = basis(moments(rays, weights, order))/(500*5*960000)
    if not 0 <= correction < initial:
        raise ArithmeticError("inconsistent projection")
    return initial, initial-correction


def both(count, order):
    basis = reduction(order, 1, coupled=True)
    return [relax(count, order, axis, _basis=basis) for axis in "yz"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=4)
    parser.add_argument("--order", type=int, default=2)
    args = parser.parse_args()
    for axis, (before, after) in zip("yz", both(args.count, args.order)):
        print(json.dumps(dict(axis=axis, initial_m_N=str(before), upper_m_N=str(after),
                              approximate_m_N=[float(before), float(after)])), flush=True)
