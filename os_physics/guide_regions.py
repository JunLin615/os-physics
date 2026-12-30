"""Locate definite and unresolved contact on a distributed spring face."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt

import numpy as np

from .elastic_roundoff import _number, _dot, _solve
from .guide_front import _basis, _LEFT, _RIGHT, pressure_budget


def controls(stiffness_N_m, residual_N, trace_m):
    """Global bicubic Bernstein intervals for the corrected solution."""
    box = [tuple(map(_number, pair)) for pair in residual_N]
    H = [tuple(map(_number, row)) for row in stiffness_N_m]
    u = tuple(map(_number, trace_m))
    if len(u) != 16 or len(box) != 16:
        raise ValueError("expected a condensed cubic end trace and residual")
    norm2 = pressure_budget(H, box, 1, 1)["dual_norm_squared_upper_J"]
    basis = _basis(1)[0]
    rows = np.kron(basis, basis)
    responses = _solve(H, rows)
    result = []
    for row, response in zip(rows, responses):
        center = _dot(row, u)
        # e is in the H-ball centered at H^-1 r/2 with squared
        # radius ||r||_*^2/4. The center also depends on the residual.
        half = [sorted((h*a/2, h*b/2)) for h, (a, b) in zip(response, box)]
        square = norm2*_dot(row, response)/4
        units = 1 << 160
        root = isqrt(int(square*units**2))
        radius = Q(root+(root*root < square*units**2), units)
        result.append((center+sum(a for a, _ in half)-radius,
                       center+sum(b for _, b in half)+radius))
    return result


def classify(intervals, gap_m, divisions, direction=1):
    """Classify closed dyadic subfaces by tensor Bernstein subdivision."""
    if (type(divisions) is not int or divisions < 1 or divisions & (divisions-1)
            or type(direction) is not int or direction not in (-1, 1)):
        raise ValueError("power-of-two divisions and signed direction required")
    gap = _number(gap_m)
    rows = [tuple(map(_number, pair)) for pair in intervals]
    if len(rows) != 16 or any(a > b for a, b in rows):
        raise ValueError("expected sixteen ordered control intervals")
    if direction == -1:
        rows = [(-b, -a) for a, b in rows]
    # One positive common scale for all entries. Each split multiplies
    # that scale by 64, so comparisons to zero remain exact.
    from math import lcm
    scale = lcm(gap.denominator, *(x.denominator for pair in rows for x in pair))
    low, high = (np.array([int((p[j]-gap)*scale) for p in rows],
                          dtype=object).reshape(4, 4) for j in (0, 1))
    halves = [np.vectorize(int, otypes=[object])(matrix*8) for matrix in (_LEFT, _RIGHT)]
    counts = dict(loaded=0, open=0, unloaded_boundary=0, unresolved=0)
    uncertain = []

    def visit(a, b, i, j, size):
        if a.min() > 0:
            counts["loaded"] += size**2
        elif b.max() < 0:
            counts["open"] += size**2
        elif b.max() == 0 and (size == 1 or not b.any()):
            counts["unloaded_boundary"] += size**2
        elif size == 1:
            counts["unresolved"] += 1
            uncertain.append([i, j])
        else:
            h = size//2
            for (m, x), (n, y) in product(enumerate(halves), repeat=2):
                visit(x @ a @ y.T, x @ b @ y.T, i+m*h, j+n*h, h)

    visit(low, high, 0, 0, divisions)
    lower = counts["loaded"]
    return dict(counts=counts, unresolved_yz=uncertain,
                fraction=[Q(lower, divisions**2), Q(lower+counts["unresolved"], divisions**2)])
