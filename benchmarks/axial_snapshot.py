"""Static force and clearance intervals from a family of rod mean temperatures."""
from itertools import product

import numpy as np

from .axial_defect import BETA, FMAX, H


def classify(force, means, gaps, error):
    """Enumerate all possible active sets on the 321 K branch.

    means and gaps are corresponding vertices of a convex hull of trial
    U means (K, absolute) and common increases of the initial gap (nm).
    error bounds the Euclidean mean error in K, including series tails.
    """
    means, gaps, force = (np.asarray(x, float) for x in (means, gaps, force))
    if (gaps.ndim != 1 or not len(gaps) or means.shape != (len(gaps), 3)
            or force.shape != (3,) or not 0 <= error < np.inf
            or np.any(gaps < 0) or force.min() < 0 or force.max() > FMAX
            or not all(np.isfinite(x).all() for x in (means, gaps, force))):
        raise ValueError("expected finite paired vertices and trial force in branch box")
    possible = []
    for mask in product((False, True), repeat=3):
        active = np.array(mask)
        ref = force*active
        scale = 400*np.exp(BETA*ref)
        slack = H@ref+122000+gaps[:, None]-means*scale
        limits = []
        for slopes in product((0., 400*321*BETA), repeat=sum(mask)):
            # For each row choose active force or inactive slack.
            # delta = -inv(Haa-D) g_a, g includes the mean error.
            change = np.zeros((3, 3))
            if any(mask):
                change[np.ix_(active, active)] = -np.linalg.inv(
                    H[np.ix_(active, active)]-np.diag(slopes))
            rows = np.where(active[:, None], change, np.eye(3)+H@change)
            value = ref+slack@rows.T
            spread = error*np.linalg.norm(rows*scale, axis=1)
            limits.append([value.min(axis=0)-spread, value.max(axis=0)+spread])
        low = np.min(np.array(limits)[:, 0], axis=0)
        high = np.max(np.array(limits)[:, 1], axis=0)
        if np.any(high < 0):
            continue
        pair = np.column_stack((np.maximum(low, 0.), high))
        possible.append(dict(active=list(mask), compression_N=(pair*active[:, None]).tolist(),
                             clearance_nm=(pair*(~active[:, None])).tolist()))
    if not possible:
        raise ArithmeticError("no contact set consistent with temperature bounds")
    def hull(key):
        bounds = np.array([r[key] for r in possible])
        return np.column_stack((bounds[:, :, 0].min(axis=0), bounds[:, :, 1].max(axis=0))).tolist()
    return dict(sets=possible, clearance_nm=hull("clearance_nm"), compression_N=hull("compression_N"))
