"""Residual and projection bounds for the first two binary64 patch Ritz modes."""
import argparse
from fractions import Fraction as Q
import json
from math import inf, isqrt, nextafter

import numpy as np
from scipy.linalg import cholesky

from .base_probe_rayleigh import integers
from .base_probe_reversal import patch_system


def root_upper(q):
    """Dyadic upper bound, with absolute rounding error at most 2^-130."""
    return Q(1+isqrt(int(q*2**260)), 2**130) if q else Q()


def upward(q):
    value = float(q)
    return nextafter(value, inf) if Q(value) < q else value


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def multiply(matrix, x):
    """Exact product using a shared integer scale per row."""
    v, scale = integers(x)
    result = []
    for row in matrix:
        j, = row.nonzero()
        a, d = integers(row[j]) if len(j) else ([], 1)
        result.append(Q(sum(w*v[i] for w, i in zip(a, j.tolist(), strict=True)), d*scale))
    return result


def dual_norm(mass, stride, rhs):
    """Upper bound on sqrt(rhs.T inv(M) rhs) via exact elimination on each chain."""
    i, j = mass.nonzero()
    if stride < 1 or np.any((i != j) & (abs(i-j) != stride)):
        raise ValueError("mass must split into tridiagonal chains")
    total = 0
    for start in range(stride):
        block = Q()
        for i in range(start, len(mass), stride):
            pivot, value = Q(float(mass[i, i])), rhs[i]
            if i != start:
                link = Q(float(mass[i, i-stride]))
                pivot -= link**2/previous
                value -= link*last/previous
            if pivot <= 0:
                raise ValueError("nonpositive mass pivot")
            block += value**2/pivot
            previous, last = pivot, value
        # Limit denominator growth across independent chains, rounding up.
        total += -(-block*2**260 // 1)
    return root_upper(Q(total, 2**260))


def third_floor(k, m, floor=6000):
    """Verify positivity on a codimension-two subspace under binary64 dot arithmetic."""
    n = len(k)
    if (type(floor) is not int or not 0 < floor <= 20000 or n < 3 or n > 4096 or n % 3 or not np.max(abs(k)) <= 1e8
            or not np.max(abs(m)) <= 10):
        raise ValueError("outside checked patch scales")
    keep = np.delete(np.arange(n), [n//3, 2*n//3])
    a = k[np.ix_(keep, keep)]-floor*m[np.ix_(keep, keep)]
    a.flat[::n-1] -= 1.
    lower = cholesky(a, lower=True)
    gram = lower @ lower.T
    error = float(np.max(abs(gram-a)))
    if not (error <= 1e-6 and np.max(gram.diagonal()) <= 1e8):
        raise ArithmeticError("could not verify third eigenvalue floor")
    return error


def bounds(system, pair, stride, *, floor=6000):
    m, k = system["mass"], system["stiffness"]
    n = len(m)
    if (any(a.dtype != np.float64 or a.shape != (n, n) or not np.array_equal(a, a.T)
            for a in (m, k)) or pair.shape != (n, 2) or pair.dtype != np.float64
            or not np.isfinite(pair).all()):
        raise ValueError("expected symmetric binary64 matrices and two finite vectors")
    error = third_floor(k, m, floor)
    modes = []
    for x in pair.T:
        mx, kx = multiply(m, x), multiply(k, x)
        v = list(map(Q, x.tolist()))
        norm2 = dot(v, mx)
        if not norm2:
            raise ValueError("zero vector")
        q = dot(v, kx)/norm2
        residual = [a-q*b for a, b in zip(kx, mx, strict=True)]
        r = dual_norm(m, stride, residual)*root_upper(1/norm2)
        modes.append((q, r, norm2, v, mx))
    (a, u, aa, x, _), (b, v, bb, _, my) = modes
    gap = b-a-u-v
    if gap <= 0 or b+v >= floor or a <= u:
        raise ArithmeticError("first pair not isolated below third floor")
    correlation = root_upper(dot(x, my)**2/(aa*bb))
    if correlation >= 1:
        raise ArithmeticError("dependent columns")
    outside = sum((r/(floor-q))**2 for q, r, *_ in modes)
    cluster = min(Q(1), root_upper(outside/(1-correlation)))
    individual = [min(Q(1), r/min(gap, floor-q)) for q, r, *_ in modes]
    # Orthogonality makes the Rayleigh error second order in the residual.
    intervals = []
    for (q, r, *_), sine in zip(modes, individual, strict=True):
        radius = min(r, r*sine/(1-sine**2)) if sine < 1 else r
        intervals.append([-upward(radius-q), upward(q+radius)])
    norms = [[dual_norm(m, stride, list(map(Q, row.tolist()))) for row in system[key]]
             for key in ("read", "loads")]

    def report(sine):
        return dict(projector_norm_upper=upward(sine),
                    read_load_abs_error=[[upward(sine*l*f) for f in norms[1]] for l in norms[0]])

    return dict(third_floor_per_s2=floor, factor_check_max_N_m=error,
                gap_lower_per_s2=-upward(-gap), pair=report(cluster),
                modes=[dict(rayleigh_per_s2=float(q), residual_upper_per_s2=upward(r),
                            eigenvalue_interval_per_s2=interval,
                            **report(s)) for (q, r, *_), s, interval in
                       zip(modes, individual, intervals, strict=True)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    args = parser.parse_args()
    with np.load(args.archive, allow_pickle=False) as data:
        for p in (5, 7):
            try:
                result = bounds(patch_system(p), data[f"vectors_{p}"][:, :2], (p+1)**2)
            except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
                result = dict(unresolved=str(exc))
            print(json.dumps(dict(degree=p, **result), allow_nan=False), flush=True)
