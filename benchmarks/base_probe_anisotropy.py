"""Split a symmetric Ritz pair with added transverse directional stiffness."""
import argparse
from fractions import Fraction
import json

import numpy as np
from scipy.linalg import eigh

from os_physics.base_response import _check_count
from .base_probe_continuum_clock import pulse
from .base_probe_ritz import product
from .base_probe_ritz_integrals import analytic, line
from .base_sync import _propagate


def directional(p, angle_deg, *, axial=None):
    """Gram matrix of n.epsilon.n, with n=(0,cos(theta),sin(theta))."""
    if not np.isfinite(angle_deg):
        raise ValueError("finite angle required")
    theta = np.deg2rad(angle_deg)
    c, s = np.cos(theta), np.sin(theta)
    x = line(2*p if axial is None else axial, 2, True)[0][0]
    (m, k, b), _ = line(p, 1, False)
    scalar = (c*c*product(x, k, m)+s*s*product(x, m, k)
              +c*s*(product(x, b, b.T)+product(x, b.T, b)))
    n = np.array([0., c, s])
    return np.kron(np.outer(n, n), scalar)


def study(p=3, count=8, angle_deg=0., modulus_Pa=480.):
    if (type(p) is not int or p < 1 or type(count) is not int
            or not 0 < count < 6*p*(p+1)**2 or not 0 <= modulus_Pa < np.inf):
        raise ValueError("positive degree, interior count and finite nonnegative modulus required")
    mass, stiffness, load, read = analytic(p)
    stiffness += modulus_Pa*directional(p, angle_deg)
    square, modes = eigh(np.asarray(stiffness, float), np.asarray(mass, float))
    if square[0] <= 0:
        raise ArithmeticError("nonpositive eigenvalue")
    knots = [Fraction(t, 1000) for t in (0, 7, 11, 20, 40)]
    force = -np.array([pulse(t) for t in knots], float) @ np.asarray(load[:, [0, 2]], float).T @ modes
    projection = np.asarray(read, float) @ modes
    windows = np.array([[.002, .009], [.009, .030]])

    def means(n):
        area = _propagate(square[:n], projection[:n], force[:, :n], np.array(knots, float),
                          windows.ravel(), 20+.0001*square[:n], .005, False, integrate=True)
        return (np.diff(area.reshape(windows.shape))/np.diff(windows))[:, 0]

    full = means(len(square))
    freq = np.sqrt(square[count-1:count+1])/(2*np.pi)
    row = dict(p=p, count=count, angle_deg=angle_deg, modulus_Pa=modulus_Pa,
               frequencies_Hz=freq.tolist(), gap_Hz=float(freq[1]-freq[0]), full_m=full.tolist())
    try:
        _check_count(count, square)
    except ValueError as exc:
        return dict(row, unresolved=str(exc))
    return dict(row, reduced_minus_full_m=(means(count)-full).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p", type=int, default=3)
    parser.add_argument("--count", type=int, default=8)
    parser.add_argument("--angle-deg", type=float, nargs="+", default=[0., 45., 90.])
    parser.add_argument("--modulus-Pa", type=float, default=480.)
    args = vars(parser.parse_args())
    for angle in args.pop("angle_deg"):
        print(json.dumps(study(angle_deg=angle, **args), allow_nan=False))
