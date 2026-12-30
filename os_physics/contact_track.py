"""Track a point heater in material coordinates on a triangular P1 surface."""
import numpy as np


def trace(nodes_m, faces, path_m, power_W, duration_s):
    """Integrate affine point power on one straight constant-velocity segment.

    Coordinates are 2D in a common material chart. Faces must form a conforming
    non-overlapping triangulation. Shared edges are counted once. Off-mesh
    portions are reported separately, with no nearest-point extrapolation.
    """
    x, f = np.asarray(nodes_m, float), np.asarray(faces)
    path, power = np.asarray(path_m, float), np.asarray(power_W, float)
    if (x.ndim != 2 or x.shape[1] != 2 or not np.isfinite(x).all()
            or f.ndim != 2 or f.shape[1] != 3 or not len(f) or f.dtype.kind not in "iu"
            or f.min() < 0 or f.max() >= len(x)
            or path.shape != (2, 2) or not np.isfinite(path).all()
            or power.shape != (2,) or not np.isfinite(power).all() or power.min() < 0
            or not 0 < duration_s < np.inf):
        raise ValueError("check surface triangles, two endpoints, nonnegative W and positive s")
    triangles = x[f]
    matrix = triangles[:, 1:]-triangles[:, :1]
    try:
        uv = (path-triangles[:, :1]) @ np.linalg.inv(matrix)
    except np.linalg.LinAlgError as exc:
        raise ValueError("degenerate triangle") from exc
    shape = np.concatenate((1-uv.sum(axis=2, keepdims=True), uv), axis=2)
    # Clip the path against the three nonnegative barycentric half-spaces.
    tol = 64*np.finfo(float).eps
    shape[abs(shape) < tol] = 0.
    a, b = shape[:, 0], shape[:, 1]
    crossing = np.divide(a, a-b, out=np.zeros_like(a), where=a != b)
    lo = np.where(a < 0, crossing, 0.).max(axis=1)
    hi = np.where(b < 0, crossing, 1.).min(axis=1)
    valid = (lo < hi) & (np.maximum(a, b) >= 0).all(axis=1)
    knots = np.unique(np.r_[0., lo[valid], hi[valid], 1.])
    energy = np.zeros(len(x))
    missing = 0.
    segments = []
    for left, right in zip(knots, knots[1:]):
        mid = (left+right)/2
        ids = np.flatnonzero(valid & (lo <= mid) & (hi >= mid))
        t = mid+np.array([-1., 1.])*(right-left)/(2*np.sqrt(3))
        interp = np.column_stack((1-t, t))
        joules = (interp @ power)*((right-left)*duration_s/2)
        if ids.size:
            i = ids[0]
            weights = np.maximum(interp @ shape[i], 0.)
            weights /= weights.sum(axis=1, keepdims=True)
            energy[f[i]] += joules @ weights
        else:
            missing += joules.sum()
        segments.append(dict(start_s=float(left*duration_s), end_s=float(right*duration_s),
                             face=int(ids[0]) if ids.size else None, energy_J=float(joules.sum())))
    return dict(nodal_J=energy.tolist(), uncovered_J=float(missing), segments=segments)
