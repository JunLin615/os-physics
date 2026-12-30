"""One-sided zero-stiffener prediction from the isotropic modal doublet."""
import argparse
import json

import numpy as np

from os_physics.base_response import _check_count
from .base_probe_anisotropy import directional, study as perturbed
from .base_probe_ritz import problem
from .base_sync import _propagate


def study(p=3, count=8, angle_deg=0., moduli=(4.8, 480.)):
    if type(p) is not int or p < 1 or type(count) is not int or not 0 < count < 6*p*(p+1)**2:
        raise ValueError("positive degree and interior count required")
    if not all(0 < value < np.inf for value in moduli):
        raise ValueError("positive perturbations required")
    # Use quadrature-assembled modes to predict the independently reassembled cases.
    meta, w, read, force, times, decay, tau, vectors = problem(
        p, (.07, .09, .05, .07), (0., 0.), return_modes=True)
    if count > 1:
        _check_count(count-1, w)
    _check_count(count+1, w)
    try:
        _check_count(count, w)
    except ValueError:
        pass
    else:
        raise ValueError("require an isotropic doublet")
    pair = slice(count-1, count+1)
    U = vectors[:, pair]
    rates, rotation = np.linalg.eigh(np.asarray(U.T @ directional(p, angle_deg) @ U, float))
    if np.isclose(*rates, rtol=1e-10, atol=0.):
        raise ArithmeticError("unresolved first-order splitting")
    slope = (rates[1]-rates[0])/(4*np.pi*np.sqrt(w[pair].mean()))
    windows = np.array(meta["windows_s"])
    read[pair] = read[pair] @ rotation
    force[:, pair] = force[:, pair] @ rotation
    w[pair], decay[pair] = w[pair].mean(), decay[pair].mean()
    area = _propagate(w[count:], read[count:], force[:, count:], times, windows.ravel(),
                      decay[count:], tau, False, integrate=True)
    limit = -(np.diff(area.reshape(windows.shape))/np.diff(windows))[:, 0]
    rows = []
    for value in moduli:
        result = perturbed(p, count, angle_deg, value)
        if "reduced_minus_full_m" in result:
            result.update(shift_m=(result["reduced_minus_full_m"]-limit).tolist(),
                          gap_remainder_Hz=float(result["gap_Hz"]-value*slope))
        rows.append(result)
    return dict(p=p, count=count, angle_deg=angle_deg, limit_m=limit.tolist(),
                slope_Hz_Pa=float(slope), cases=rows, isotropic="unresolved")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p", type=int, default=3)
    parser.add_argument("--count", type=int, default=8)
    parser.add_argument("--angle-deg", type=float, default=0.)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
