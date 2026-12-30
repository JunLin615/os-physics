"""Track a point heater in material coordinates on a triangular P1 surface."""
import numpy as np


def trace(nodes_m, faces, path_m, power_W, duration_s):
    """Integrate affine point power on one straight constant-velocity segment.

    Coordinates are 2D in a common material chart. Faces must form a conforming
    non-overlapping triangulation. Shared edges are counted once. Off-mesh
    portions are reported separately, with no nearest-point extrapolation.
    """
    power = np.asarray(power_W, float)
    if power.shape != (2,) or not np.isfinite(power).all() or power.min() < 0:
        raise ValueError("two nonnegative endpoint powers in W required")
    energy = np.zeros(len(nodes_m))
    missing = 0.
    segments = []
    for left, right, i, ids, shape in _pieces(nodes_m, faces, path_m, duration_s):
        mid = (left+right)/2
        t = mid+np.array([-1., 1.])*(right-left)/(2*np.sqrt(3))
        interp = np.column_stack((1-t, t))
        joules = (interp @ power)*((right-left)*duration_s/2)
        if i is not None:
            energy[ids] += joules @ _weights(interp, shape)
        else:
            missing += joules.sum()
        segments.append(dict(start_s=float(left*duration_s), end_s=float(right*duration_s),
                             face=i, energy_J=float(joules.sum())))
    return dict(nodal_J=energy.tolist(), uncovered_J=float(missing), segments=segments)


def _weights(interp, shape):
    weights = np.maximum(interp @ shape, 0.)
    return weights/weights.sum(axis=1, keepdims=True)


def _pieces(nodes_m, faces, path_m, duration_s):
    x, f = np.asarray(nodes_m, float), np.asarray(faces)
    path = np.asarray(path_m, float)
    if (x.ndim != 2 or x.shape[1] != 2 or not np.isfinite(x).all()
            or f.ndim != 2 or f.shape[1] != 3 or not len(f) or f.dtype.kind not in "iu"
            or f.min() < 0 or f.max() >= len(x)
            or path.shape != (2, 2) or not np.isfinite(path).all()
            or not 0 < duration_s < np.inf):
        raise ValueError("check surface triangles, two endpoints and positive s")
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
    for left, right in zip(knots, knots[1:]):
        mid = (left+right)/2
        ids = np.flatnonzero(valid & (lo <= mid) & (hi >= mid))
        if ids.size:
            i = int(ids[0])
            yield left, right, i, f[i], shape[i]
        else:
            yield left, right, None, None, None


def exchange(nodes_m, faces, path_m, conductance_W_K, duration_s):
    """Two J/K matrices for temperatures ordered [shoe point, platen nodes].

    Apply to endpoint temperatures and sum to obtain *outgoing* nodal joules.
    Off-mesh conductance-time is returned separately, with no exchange.
    """
    from scipy.sparse import coo_matrix

    h = np.asarray(conductance_W_K, float)
    if h.shape != (2,) or not np.isfinite(h).all() or h.min() < 0:
        raise ValueError("two nonnegative endpoint conductances in W/K required")
    xi = np.array([-np.sqrt(.6), 0., np.sqrt(.6)])
    w = np.array([5., 8., 5.])/9
    missing = 0.
    rows, cols, data = [], [], [[], []]
    for left, right, i, ids, shape in _pieces(nodes_m, faces, path_m, duration_s):
        half = (right-left)/2
        t = (left+right)/2+half*xi
        interp = np.column_stack((1-t, t))
        scale = duration_s*half*w*(interp @ h)
        if i is None:
            missing += scale.sum()
            continue
        jump = np.column_stack((np.ones(3), -_weights(interp, shape)))
        indices = np.r_[0, ids.astype(int)+1]
        rows.extend(np.repeat(indices, 4))
        cols.extend(np.tile(indices, 4))
        # Two shape factors, linear conductance and linear temperature.
        for column, basis in zip(data, interp.T):
            column.extend(((jump.T*(scale*basis)) @ jump).ravel())
    size = len(nodes_m)+1
    old, new = (coo_matrix((values, (rows, cols)), shape=(size, size)).tocsr() for values in data)
    return old, new, float(missing)
