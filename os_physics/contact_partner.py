"""Re-pair fixed shoe quadrature with a moving P1 counterface along +x."""
import numpy as np


def locate(reference_yz_m, faces, current_yz_m, points_yz_m):
    """Dense interpolation rows on a conforming one-to-one material chart.

    Coordinates are metres. Require positive winding in both configurations.
    A shared edge is counted once. Reject off-chart points rather than
    prescribing an unobserved force or silently erasing friction history.
    """
    x, y, q = [np.asarray(a, float) for a in (reference_yz_m, current_yz_m, points_yz_m)]
    f = np.asarray(faces)
    if (x.ndim != 2 or x.shape[1] != 2 or y.shape != x.shape or q.ndim != 2
            or q.shape[1] != 2 or not len(q) or not np.isfinite(q).all()
            or not np.isfinite([x, y]).all() or f.ndim != 2 or f.shape[1] != 3
            or not len(f) or f.dtype.kind not in "iu" or f.min() < 0 or f.max() >= len(x)):
        raise ValueError("finite 2D material and current charts, triangles and points required")
    for chart in (x, y):
        tri = chart[f]
        edges = tri[:, 1:]-tri[:, :1]
        if np.any(np.linalg.det(edges) <= 0.) or np.any(np.linalg.cond(edges) > 1e8):
            raise ValueError("folded, reversed or poorly conditioned partner face")
    uv = (q-tri[:, :1]) @ np.linalg.inv(edges)
    bary = np.concatenate([1.-uv.sum(axis=2, keepdims=True), uv], axis=2)
    tol = 64*np.finfo(float).eps
    match = (bary >= -tol).all(axis=2)
    if not match.any(axis=0).all():
        raise ValueError(f"{int((~match.any(axis=0)).sum())} points outside partner chart")
    owner = match.argmax(axis=0)
    rows = np.arange(len(q))
    shape = np.zeros((len(q), len(x)))
    shape[rows[:, None], f[owner]] = np.maximum(0., bary[owner, rows])
    shape /= shape.sum(axis=1, keepdims=True)
    for j, i in zip(*np.nonzero(match & (np.arange(len(f))[:, None] != owner))):
        if np.max(abs(shape[i, f[j]]-bary[j, i])) > 4*tol:
            raise ValueError("ambiguous partner on overlapping charts")
    return shape, owner
