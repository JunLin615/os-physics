"""Static force and clearance intervals from a family of rod mean temperatures."""
from os_physics.axial_snapshot import _ranges, _report

import numpy as np

from .axial_defect import BETA, FMAX, H


def classify(force, means, gaps, error):
    """Enumerate all possible active sets on the 321 K branch.

    means and gaps are corresponding vertices of a convex hull of trial
    U means (K, absolute) and common or per-rod increases of the initial gap (nm).
    error bounds the Euclidean mean error in K, including series tails.
    """
    means, gaps, force = (np.asarray(x, float) for x in (means, gaps, force))
    if gaps.ndim == 1:
        gaps = gaps[:, None]
    if (gaps.ndim != 2 or gaps.shape[1] not in (1, 3) or not len(gaps) or means.shape != (len(gaps), 3)
            or force.shape != (3,) or not 0 <= error < np.inf
            or np.any(gaps < 0) or force.min() < 0 or force.max() > FMAX
            or not all(np.isfinite(x).all() for x in (means, gaps, force))):
        raise ValueError("expected finite paired vertices and trial force in branch box")
    sets = _ranges(H, force, means, gaps+2000, error, 300., 400.,
                   np.full(3, BETA), 321.)
    return _report(sets, "clearance_nm")
