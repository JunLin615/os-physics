"""Hold out a transverse pulse and audit every admissible Ritz truncation."""
import argparse
from fractions import Fraction
import json

import numpy as np
from scipy.linalg import eigh

from os_physics.base_response import _check_count
from .base_probe_anisotropy import directional
from .base_probe_continuum_clock import pulse
from .base_probe_ritz_integrals import analytic
from .base_probe_ritz_time import reference


def contributions(p, angle_deg, modulus_Pa, *, axial=None):
    """Return squared frequencies and [mode, window, axis (y,z), drive] means."""
    if type(p) is not int or p < 1 or not 0 <= modulus_Pa < np.inf:
        raise ValueError("positive degree and finite nonnegative modulus required")
    if axial is not None and (type(axial) is not int or axial < 1):
        raise ValueError("positive axial degree required")
    m, k, load, read = analytic(p, axial=axial)
    k += modulus_Pa*directional(p, angle_deg, axial=axial)
    square, modes = eigh(np.asarray(k, float), np.asarray(m, float))
    if square[0] <= 0:
        raise ArithmeticError("nonpositive Ritz eigenvalue")
    side = read.reshape(3, -1)[[0, 2, 1]].ravel()
    projection = np.asarray([side, read], float) @ modes
    knots = (0, 4, 7, 11, 13, 20, 40)
    times = np.asarray(knots)*.001
    nominal = np.array([pulse(Fraction(t, 1000)) for t in knots], float)
    transverse = np.interp(knots, [0, 4, 13], [0., 1., 0.])
    participation = -np.asarray(load, float).T @ modes
    force = nominal @ participation[[0, 2]]
    means = np.empty((len(square), 2, 2))
    for j, value in enumerate(square):
        for i, drive in enumerate((force[:, j], transverse*participation[1, j])):
            means[j, :, i] = reference([value], [1.], drive[:, None], times, .005,
                                        [.002, .009, .009, .030], 35)
    return square, projection.T[:, None, :, None]*means[:, :, None, :]


def study(p=3, angle_deg=0., modulus_Pa=480., limit_m=1e-8, counts=(7, 8, 9)):
    if not 0 <= limit_m < np.inf:
        raise ValueError("finite nonnegative limit required")
    square, terms = contributions(p, angle_deg, modulus_Pa)
    # Direct omitted sums avoid subtracting nearly equal full and retained responses.
    errors = np.zeros((len(square)+1, 2, 2, 2))
    errors[:-1] = -np.cumsum(terms[::-1], axis=0)[::-1]
    _, singular, right = np.linalg.svd(errors)
    worst = singular[:, :, 0].max(axis=1)
    allowed = []
    rejected = {}
    for n in range(1, len(square)+1):
        try:
            _check_count(n, square)
        except ValueError as exc:
            rejected[n] = str(exc)
        else:
            allowed.append(n)
    passing = [n for n in allowed if worst[n] <= limit_m]
    last_failure = max((n for n in allowed if worst[n] > limit_m), default=0)
    stable = next(n for n in allowed if n > last_failure)
    rows = []
    extra = [last_failure] if last_failure else []
    for n in dict.fromkeys([*counts, passing[0], *extra, stable]):
        if type(n) is not int or not 1 <= n <= len(square):
            raise ValueError("invalid mode count")
        if n in rejected:
            rows.append(dict(count=n, unresolved=rejected[n]))
            continue
        w = int(np.argmax(singular[n, :, 0]))
        rows.append(dict(count=n, reduced_minus_full_m=errors[n].tolist(),
                         worst_m=float(worst[n]), window_index=w,
                         drive_coefficients=right[n, w, 0].tolist()))
    return dict(p=p, angle_deg=angle_deg, modulus_Pa=modulus_Pa, limit_m=limit_m,
                axes=["y", "z"], drives=["nominal", "transverse"], windows_ms=[[2, 9], [9, 30]],
                full_m=(-errors[0]).tolist(), first_passing=passing[0],
                all_later_admissible_pass_from=stable, trials=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p", type=int, default=3)
    parser.add_argument("--angle-deg", type=float, default=0.)
    parser.add_argument("--modulus-Pa", type=float, default=480.)
    parser.add_argument("--limit-m", type=float, default=1e-8)
    parser.add_argument("--counts", type=int, nargs="+", default=[7, 8, 9])
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
