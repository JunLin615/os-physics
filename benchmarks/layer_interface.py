"""Continuum work enclosure for a moving planar material interface."""
from fractions import Fraction as Q
from itertools import product
import json
from math import comb, isqrt

import numpy as np

from os_physics.monitor_bracket import _round
from .layer_exact_work import base, corrections, exact_trials, integrated

LAWS = [(70_000_000_000, Q(23, 100)), (35_000_000_000, Q(31, 100))]


def controls(poly, start, stop):
    """Degree-seven Bernstein coefficients on [start,stop]."""
    n = len(poly)-1
    shifted = [sum(comb(i, j)*start**(i-j)*poly[i] for i in range(j, n+1))*(stop-start)**j
               for j in range(n+1)]
    return np.array([sum(Q(comb(k, j), comb(n, j))*shifted[j] for j in range(k+1))
                     for k in range(n+1)], object)


def profiles(corner):
    return trial_profiles(*exact_trials(True, corner, (1, 1), False))


def trial_profiles(t, fields, coeff, local=None):
    """Optionally track a separate single-corner lift energy."""
    count = 3 if local is None else 4
    nominal = np.full(count, Q())
    changes = np.full((2, 8, count), Q())
    for cell, y, z in product(range(6), range(t), range(t)):
        patch = corrections(cell, y, z, coeff, t)
        movable = cell in (2, 3)
        for material in (range(2) if movable else [cell//3]):
            E, nu = LAWS[material]
            raw = base(cell, y, z, fields, True, E, nu, t, material=material)
            direct = integrated(raw, E, nu, t, primitive=movable)
            terms = integrated(raw-patch, E, nu, t, primitive=movable)
            center = terms[..., 0, 1]/2-direct[..., 0, 1]
            row = np.stack([center, terms[..., 0, 0], terms[..., 1, 1]], axis=-1)
            if local is not None:
                lift = base(cell, y, z, local, True, E, nu, t, material=material)
                energy = integrated(lift, E, nu, t, primitive=movable)[..., 1, 1]
                row = np.concatenate([row, energy[..., None]], axis=-1)
            if material == cell//3:
                nominal += row.sum(axis=0) if movable else row
            if movable:
                changes[cell-2] += (1-2*material)*row
    # Moving left replaces material 0 by 1 on [r,1]. Moving right
    # replaces 1 by 0 on [0,r]. Both changes vanish at the old joint.
    changes[0, 0] -= changes[0].sum(axis=0)
    changes[:, 0] += nominal
    return changes


def control_hull(changes, tolerance_um):
    span = Q(tolerance_um)*Q(3, 10000)
    if not 0 <= span <= 1:
        raise ValueError("interface must stay within adjacent axial cells")
    return np.vstack([controls(changes[0], 1-span, Q(1)), controls(changes[1], Q(), span)])


def envelope(changes, tolerance_um, corner):
    c, a, b = control_hull(changes, tolerance_um).T
    square = max(a)*max(b)/4
    scale = 1 << 100
    radius = Q(isqrt(int(square*scale**2))+1, scale)
    lo, hi = min(c)-radius, max(c)+radius
    result = dict(tolerance_um=tolerance_um, limits_N=[_round(lo, -1), _round(hi)])
    if corner:
        result["weighted_xx_Pa"] = [_round(lo*1440000, -1), _round(hi*1440000)]
    return result


if __name__ == "__main__":
    for corner in (False, True):
        data = profiles(corner)
        print(json.dumps([envelope(data, u, corner) for u in (0, 1, 10, 100, 1000)],
                         allow_nan=False), flush=True)
