"""Propagate a static residual through the monotone one-sided shoe law."""
import numpy as np
from scipy.linalg import cho_factor, cho_solve

from .fixture_mass_cut import enclosure, force_interval


def shift(op, basis, bounds):
    """Bound the common initial displacement change to the exact cut equilibrium."""
    trace, grid = op["trace"], op["penetration_m"]
    elastic = op["bulk"]+op["pads"]+op.get("horizontal", 0)
    factor = cho_factor(.5*(elastic+elastic.T).toarray())
    gram = trace @ cho_solve(factor, trace.T.toarray())
    gain = np.sqrt(np.max(np.sum((basis @ gram)*basis, axis=-1)))
    jac = op["cut_jacobian"].toarray()
    root = np.linalg.cholesky(gram)
    minimum, maximum = force_interval(grid, jac, root, gain, bounds)
    r = op["residual_N"]
    algebraic = np.sqrt(r @ cho_solve(factor, r))
    hi = algebraic+maximum
    lo = max(0., minimum-algebraic, algebraic-maximum)

    def amplification(matrix):
        return 1.+np.linalg.eigvalsh(root.T @ matrix @ root)[-1]

    # The secant lies between zero and the fully closed tangent.
    full = enclosure(np.ones_like(grid), 0)[0]
    squared_time = np.trace(cho_solve(factor, op["mass"].toarray()))
    return dict(elastic_sqrtJ=[lo/amplification(full), hi], normal_m=gain*hi,
                mass_sqrtkg_m=np.sqrt(squared_time)*hi, energy_sqrtJ=np.sqrt(amplification(jac))*hi)
