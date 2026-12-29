"""Which load contrasts survive moving and re-zeroing the pad?"""
import json

import numpy as np

from .pad_drift import CHECK, POINT, SCALE, layouts, readings, sensitivity, tetra


def compare(extra, offsets=(.05, 5., 10.), references=()):
    """Second installation has changes in rest (µm), force zero (N) and datum (nm)."""
    primary = layouts()["loaded"]
    extra = list(extra)
    if not extra or any(len(r)!=3 or not np.isfinite(r).all() or abs(r[0])>20
                        or abs(r[2])>1 for r in extra):
        raise ValueError("use finite reinstalled runs within 20 K and physical directions")
    offsets = np.asarray(offsets, float)
    if offsets.shape!=(3,) or not np.isfinite(offsets).all():
        raise ValueError("three finite installation shifts required")
    columns = [0, 5, 7]
    moved = POINT.copy()
    moved[columns] += offsets
    # Keep the new offset variables physically independent of the original setting.
    def block(p, runs):
        return np.concatenate([readings(p, r)[1::2] for r in runs])

    a = sensitivity(lambda p: block(p, primary), POINT)
    b = sensitivity(lambda p: block(p, extra), moved)
    anchors = np.eye(9)[[7, 8]]*np.array([[5.], [2.]])
    matrix = np.vstack([a, anchors, b])
    nuisance = np.zeros((len(matrix), 3))
    nuisance[-len(b):] = b[:, columns]
    ref = np.zeros((len(references), 3))
    for i, (j, sigma) in enumerate(references):
        if type(j) is not int or j not in range(3) or not 0 < sigma < np.inf:
            raise ValueError("use offset index 0 to 2 with positive reference sigma")
        ref[i, j] = SCALE[columns[j]]/sigma
    matrix = np.pad(matrix, ((0, len(ref)), (0, 0)))
    nuisance = np.vstack([nuisance, ref])
    # Remove exactly the identifiable subspace of the installation nuisance.
    u, s, _ = np.linalg.svd(nuisance, full_matrices=False)
    rank = int(np.linalg.matrix_rank(nuisance))
    q = u[:, :rank]
    reduced = matrix-q @ (q.T @ matrix)
    target = sensitivity(lambda p: readings(p, CHECK), POINT)[0]
    row = dict(extra=extra, offsets=offsets.tolist(), references=references,
               offset_rank=rank, offset_singular=s.tolist(),
               primary_rank=int(np.linalg.matrix_rank(reduced)))
    if row["primary_rank"] == 9:
        row["original_check_std_N"] = float(np.linalg.norm(target @ np.linalg.pinv(reduced)))
    return row


def bias(extra, offsets=(.05, 5., 10.)):
    """Linearized effect of incorrectly treating the new installation as unchanged."""
    primary = layouts()["loaded"]
    moved = POINT.copy()
    moved[[0, 5, 7]] += offsets
    delta = np.concatenate([(tetra(moved, r)-tetra(POINT, r))[1::2] for r in extra])
    def observations(p):
        return np.r_[np.concatenate([readings(p, r)[1::2] for r in primary+extra]),
                     p[7]/2, p[8]*200]
    matrix = sensitivity(observations, POINT)
    mismatch = np.r_[np.zeros(2*len(primary)), delta, 0., 0.]
    z = np.linalg.lstsq(matrix, mismatch, rcond=None)[0]
    target = sensitivity(lambda p: readings(p, CHECK), POINT)[0]
    return dict(predicted_bias_N=float(target @ z),
                linear_chi_square=float(np.linalg.norm(matrix @ z-mismatch)**2))


def study():
    minimal = [(3., 0., .4), (9., 0., .4)]
    for extra in (minimal, minimal+[(3., 100., .4), (9., 100., .4)]):
        yield dict(free=compare(extra), anchored=compare(extra, references=[(0, .002), (1, 1.), (2, 2.)]),
                   ignored=bias(extra))


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
