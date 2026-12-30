"""Bracket the continuum static compliance of the fixed tip patch by rational work."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np
from scipy.sparse.linalg import splu

from .base_probe_brick import bricks
from .base_probe_sparse_patch import assemble


def overlap(a, b):
    """Volume common to two parallel-sided strips shifted by a and b."""
    w, length = Q(1, 50), Q(1, 5)
    gap = abs(a-b)
    stop = min(length, w/gap) if gap else length
    return w*stop*(w-gap*stop/2)


def gram(a, b):
    # Strip direction (1,0,a). C^-1 stress product for lambda=mu.
    product = (1+a*b)**2-(1+a*a)*(1+b*b)/5
    return 2500**2*overlap(a, b)*product/960000


def complementary(slopes):
    """Tip traction sum of shifted unit-resultant rank-one stresses."""
    slopes = list(map(Q, slopes))
    if (len(slopes) < 2 or len(set(slopes)) != len(slopes)
            or min(slopes) < Q(-3, 20) or max(slopes) > Q(1, 4)):
        raise ValueError("use distinct slopes inside the beam")
    n = len(slopes)
    # Minimize complementary work at zero axial and unit vertical tip load.
    rows = [[gram(a, b) for b in slopes]+[Q(1), a, Q(0)] for a in slopes]
    rows += [[Q(1)]*n+[Q(0)]*3, slopes+[Q(0), Q(0), Q(1)]]
    for i in range(len(rows)):
        pivot = rows[i][i]
        if not pivot:
            raise ArithmeticError("singular stress system")
        rows[i] = [x/pivot for x in rows[i]]
        for j, row in enumerate(rows):
            if i != j:
                rows[j] = [x-row[i]*y for x, y in zip(row, rows[i], strict=True)]
    weights = [row[-1] for row in rows[:n]]
    if sum(weights) or sum(a*x for a, x in zip(slopes, weights, strict=True)) != 1:
        raise ArithmeticError("tip balance failed")
    return -rows[-1][-1], weights


def potential(n, scale=10**12):
    """Evaluate 2r'u-u'Ku exactly on any rational conforming displacement."""
    if type(scale) is not int or scale <= 0:
        raise ValueError("positive integer scale required")
    _, K, _, read = assemble(n)
    _, (stencil, factor), _, (r, _) = bricks(n)
    u = [round(float(x)*scale) for x in splu(K).solve(read)]
    A = stencil.tocoo()
    energy = sum(int(v)*u[i]*u[j] for i, j, v in zip(A.row, A.col, A.data, strict=True))
    work = sum(a*b for a, b in zip(r, u, strict=True))
    return 2*work/scale-factor*energy/scale**2


def bracket(n=4, strips=9):
    if type(strips) is not int or strips < 2:
        raise ValueError("at least two strips required")
    slopes = [Q(-3, 20)+Q(2*i, 5*(strips-1)) for i in range(strips)]
    upper, weights = complementary(slopes)
    lower = potential(n)
    if not 0 <= lower <= upper:
        raise ArithmeticError("inconsistent work bracket")
    return dict(n=n, slopes=list(map(str, slopes)), weights=list(map(str, weights)),
                lower_m_N=str(lower), upper_m_N=str(upper),
                approximate_m_N=[float(lower), float(upper)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=4)
    p.add_argument("--strips", type=int, nargs="+", default=[2, 5, 9, 17])
    args = p.parse_args()
    for strips in args.strips:
        print(json.dumps(bracket(args.n, strips), allow_nan=False))
