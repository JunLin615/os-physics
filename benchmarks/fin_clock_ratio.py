"""Absorb the common material response into the free per-run complex drive."""
from fractions import Fraction as Q

import numpy as np

from benchmarks.fin_clock_lp import _round
from benchmarks.fin_clock_space import _sqrt


def _modulus(z):
    return _sqrt(Q(z.real)**2+Q(z.imag)**2)


def normalize(vertices, residual):
    """Keep channel 0 fixed and bound the normalized change of channel 1."""
    if (np.shape(vertices) != (2, 8) or np.shape(residual) != (2,)
            or not np.all(np.isfinite(vertices)) or not np.all(np.isfinite(residual))
            or np.any(np.asarray(residual) < 0)):
        raise ValueError("require two bounded eight-corner channels")
    a, b = np.asarray(vertices, complex)
    ea, eb = map(Q, residual)
    eta = max(map(_modulus, a))+ea
    if eta >= 1:
        raise ValueError("reference port may vanish")
    # Relative change after drive rescaling is (u1-u0)/(1+u0).
    # Compare its numerator with (1+u0) times the stored contrast.
    contrast = b-a
    loss = max(_sqrt((Q(y.real)-Q(x.real)-Q(d.real))**2+
                     (Q(y.imag)-Q(x.imag)-Q(d.imag))**2)
               for x, y, d in zip(a, b, contrast, strict=True))
    tail = (ea+eb+loss+eta*max(map(_modulus, contrast)))/(1-eta)
    return np.array([np.zeros_like(contrast), contrast]), np.array([0., _round(tail, 1)])
