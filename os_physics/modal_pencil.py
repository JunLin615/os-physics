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
    Raises ArithmeticError if positivity or separation is unresolved.
    """
    square = list(map(_exact, square))
    n = len(square)
    if type(count) is not int or not 0 < count < n:
        raise ValueError("cut must leave both retained and omitted modes")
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
    gap = square[count]-square[count-1]
    if square[0] <= error or gap <= 2*error:
        raise ArithmeticError("positive spectrum or cut separation unresolved")
    return dict(mass_defect=g, stiffness_defect_s2=h, square_error_s2=error,
                cut_gap_lower_s2=gap-2*error, projector_error=error/(gap-error),
                normalization_error=g/(1-g))
