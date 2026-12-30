"""From nodal residual to equilibrium error in a fixed P2 bar."""
import argparse
from fractions import Fraction as Q
from functools import partial
import json
from math import inf, isqrt, nextafter

import numpy as np

from benchmarks.replay_gap_coupled import _rows, _defect
from benchmarks.replay_gap_patch import audit
from benchmarks.replay_gap_residual import assess


def coercivity(k):
    """Lower eigenvalue bound for the exact symmetric part of a stored matrix."""
    a = k.toarray()
    sym = (a+a.T)/2
    try:
        lower = np.linalg.cholesky(sym)
        inverse = np.linalg.inv(sym)
    except np.linalg.LinAlgError:
        return None
    # Restore unrounded symmetric entries before checking the candidates.
    rows = [dict(row) for row in _rows(k)]
    transpose = [dict(row) for row in _rows(k.T)]
    exact = [{j: (r.get(j, 0)+s.get(j, 0))/2 for j in r.keys() | s.keys()}
             for r, s in zip(rows, transpose)]
    defect, norm = _defect(exact, inverse)
    if defect >= 1 or not norm:
        return None
    separation = (1-defect)/norm
    # The inverse bound excludes eigenvalues near zero, not negative
    # eigenvalues. Compare to a positive semidefinite Gram matrix as well.
    ratios = [[float(x).as_integer_ratio() for x in row[:i+1]] for i, row in enumerate(lower)]
    unit = max(q for row in ratios for p, q in row)
    l = [[p*(unit//q) for p, q in row] for row in ratios]
    sums = [Q(0)]*len(l)
    for i, row in enumerate(l):
        for j in range(i+1):
            gram = Q(sum(x*y for x, y in zip(row, l[j])), unit**2)
            diff = abs(exact[i].get(j, 0)-gram)
            sums[i] += diff
            if i != j:
                sums[j] += diff
    return separation if max(sums) < separation else None


def _upper_root(value):
    """Rational square-root ceiling with an outward binary64 conversion."""
    scale = 1 << 160
    high = Q(isqrt(value.numerator*scale**2//value.denominator)+1, scale)
    return nextafter(float(high), inf)


def bounds(k, free, lo, hi, total_spring):
    lam = coercivity(k[free][:, free])
    if lam is None:
        return dict(unresolved="positive stiffness not established")
    squared = sum(max(abs(lo[i]), abs(hi[i]))**2 for i in free)
    # Strong monotonicity and firm nonexpansiveness of positive part:
    # lam*x^2 + y^2 <= ||r|| x for nodal error x and weighted
    # compression error y. Maximize over x before bounding total force.
    return dict(coercivity_N_m=nextafter(float(lam), 0.),
                displacement_l2_m=_upper_root(squared/lam**2),
                compression_error_N=_upper_root(total_spring*squared/(4*lam)))


def study(level, depth=10, *, signs=(1, 1, 1), shape=(4, 2, 1), verify=None):
    row = audit(0, depth, signs=signs, shape=shape, verify=verify,
                update=partial(assess, level=level, depth=depth, estimate=bounds))
    if "rebalanced" in row:
        error = row["rebalanced"]["error"].get("compression_error_N")
        if error is not None:
            # fixed_N was converted to nearest binary64. Enlarge before
            # arithmetic and after the final addition or subtraction.
            a, b = row["fixed_N"]
            row["equilibrium_force_N"] = [max(0., nextafter(nextafter(a, -inf)-error, -inf)),
                                          nextafter(nextafter(b, inf)+error, inf)]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, default=6)
    parser.add_argument("--depth", type=int, default=10)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
