"""Rational bounds for a complete candidate basis of a symmetric definite pencil."""
from fractions import Fraction as Q
from math import lcm

import numpy as np

from .modal_gate_box import _exact


def _integers(matrix, n):
    matrix = np.asarray(matrix, dtype=object)
    if matrix.shape != (n, n):
        raise ValueError("expected square matrices and a complete candidate basis")
    values = [_exact(x) for x in matrix.flat]
    scale = lcm(*(x.denominator for x in values))
    return np.array([x.numerator*(scale//x.denominator) for x in values],
                    dtype=object).reshape(matrix.shape), scale


def _defect(matrix, basis, divisor, diagonal):
    # The infinity norm bounds the spectral norm of each symmetric defect.
    a, d = _integers(matrix, len(basis))
    if not np.array_equal(a, a.T):
        raise ValueError("provide a symmetric matrix")
    gram = basis.T @ (a @ basis)
    scale = d*divisor**2
    return max(Q(sum(abs(row))-abs(row[i]), scale)+abs(Q(row[i], scale)-diagonal[i])
               for i, row in enumerate(gram))


def certify(mass, stiffness, square, modes, count):
    """Bound squared-frequency and subspace errors at a mode cut.

    Pass symmetric reference M,K, ascending squared angular frequencies
    D (s^-2), a full matrix V of mass-normalized candidate columns, and
    the number of retained columns. Fractions and floats are taken exactly.
    Projectors are compared in coordinates of V (V.T M V)^(-1/2).
    Set count=0 for the whole spectrum without a cut gap.
    Raises ArithmeticError if positivity or separation is unresolved.
    """
    square = list(map(_exact, square))
    n = len(square)
    if type(count) is not int or not 0 <= count < n:
        raise ValueError("count must be nonnegative and leave modes to bound")
    if square[0] <= 0 or square != sorted(square):
        raise ValueError("require ordered positive squared frequencies")
    basis, scale = _integers(modes, n)
    g = _defect(mass, basis, scale, [1]*n)
    if g >= 1:
        raise ArithmeticError("mass normalization unresolved")
    h = _defect(stiffness, basis, scale, square)
    # R=(V.T M V)^(-1/2), ||R-I|| <= (1-g)^(-1/2)-1.
    # Bound R H R - D by R(H-D)R + (R-I)D R + D(R-I).
    error = (h+square[-1]*g)/(1-g)
    gap = square[count]-square[count-1] if count else None
    if square[0] <= error or (count and gap <= 2*error):
        raise ArithmeticError("positive spectrum or cut separation unresolved")
    return dict(mass_defect=g, stiffness_defect_s2=h, square_error_s2=error,
                cut_gap_lower_s2=gap-2*error if count else None,
                projector_error=error/(gap-error) if count else Q(),
                normalization_error=g/(1-g))


def _root(q):
    from math import isqrt

    if not q:
        return Q()
    a, b = isqrt(q.numerator), isqrt(q.denominator)
    if a*a == q.numerator and b*b == q.denominator:
        return Q(a, b)
    return Q(isqrt(q*2**320 // 1)+1, 2**160)


def _norm(row):
    return _root(sum((x*x for x in row), Q()))


def tail_error(mass, stiffness, square, modes, count, times, loads, readout,
               force, projection, decay, *, mass_per_s, stiffness_s):
    """Bound absolute readout error between exact and frozen omitted modes.

    Reference loads (N) have one row per knot, one column per free DOF.
    The reference readout acts on DOFs in metres. Use piecewise linear
    loads, rest initial state, and reference Rayleigh damping. The three
    frozen arrays force, projection and decay contain omitted modes only,
    as for modal_gate_box.averages. The bound applies throughout the drive
    and after a common passive first-order filter and normalized exposure.
    For count=0 supply all modes to bound the full forced response.
    Matrices of readout and projection rows return one report per row.
    """
    square = list(map(_exact, square))
    bounds = certify(mass, stiffness, square, modes, count)
    times = list(map(_exact, times))
    n, h = len(square), len(square)-count
    if len(times) < 2 or any(b <= a for a, b in zip(times, times[1:])):
        raise ValueError("increasing drive times required")

    def array(data, shape):
        a = np.asarray(data, object)
        if a.shape != shape:
            raise ValueError("check free DOFs, omitted mode count and knot count")
        return np.vectorize(_exact, otypes=[object])(a)

    basis = array(modes, (n, n))
    load = array(loads, (len(times), n)) @ basis
    single = np.ndim(readout) == 1
    if single:
        readout, projection = [readout], [projection]
    if np.ndim(readout) != 2 or not len(readout):
        raise ValueError("give a vector or rows of readout coefficients")
    reads = array(readout, (len(readout), n)) @ basis
    f = array(force, (len(times), h))
    projections = array(projection, (len(readout), h))
    d = array(decay, (h,))
    alpha, beta = _exact(mass_per_s), _exact(stiffness_s)
    if min(alpha, beta, min(d)) < 0:
        raise ValueError("nonnegative damping required")
    eps = bounds["square_error_s2"]
    angle = bounds["projector_error"]
    normalization = bounds["normalization_error"]
    # Exact high projector P acts on the normalized drive. The reference
    # coordinate load below the nominal cut leaks by at most the angle.
    load_error = max(normalization*_norm(row)+angle*_norm(row[:count])
                     + _norm(row[count:]-frozen)
                     for row, frozen in zip(load, f, strict=True))
    damping_error = max(abs(a-alpha-beta*b) for a, b in zip(d, square[count:], strict=True))

    # Frozen displacement and velocity by superposition of step responses.
    variation = _norm(f[0])+sum(_norm(delta) for delta in np.diff(f, axis=0))
    q = 2*variation/square[count]
    velocity = variation*_root(1/square[count])
    # Energy estimate for the reference high response minus P q_frozen.
    residual = load_error+eps*(q+beta*velocity)+damping_error*velocity
    projected = (times[-1]-times[0])*residual*_root(1/(square[count]-eps))
    reports = []
    for read, p in zip(reads, projections, strict=True):
        read_error = normalization*_norm(read)+_norm(read[count:]-p)
        error = (1+normalization)*_norm(read)*(projected+angle*q)+read_error*q
        reports.append(dict(**bounds, load_error=load_error, read_error=read_error,
                            damping_error_per_s=damping_error, projected_error=projected,
                            readout_error_m=error))
    return reports[0] if single else reports
