"""Integrate a prescribed affine unilateral pressure field on P1 faces."""
import numpy as np
from scipy.sparse import coo_matrix

from ._stops import _rule


def _positive(values):
    vertices = np.eye(3)
    polygon = []
    for i, value in enumerate(values):
        prev = values[i-1]
        if (value > 0) != (prev > 0):
            fraction = prev/(prev-value)
            polygon.append(vertices[i-1]*(1-fraction)+vertices[i]*fraction)
        if value > 0:
            polygon.append(vertices[i])
    for i in range(2, len(polygon)):
        yield np.array([polygon[0], polygon[i-1], polygon[i]])


def operator(nodes_m, faces, signed_Pa, slope_W_m2K_Pa, background_W_m2K=0.):
    """Return CSR B in W/K. Nodal outward power is B @ (T - bath_K)."""
    x = np.asarray(nodes_m, float)
    p = np.asarray(signed_Pa, float)
    ids = np.asarray(faces)
    if (x.ndim != 2 or x.shape[1] != 3 or p.shape != (len(x),)
            or not np.isfinite(x).all() or not np.isfinite(p).all()):
        raise ValueError("use finite xyz and one signed pressure per node")
    if (ids.ndim != 2 or ids.shape[1] != 3 or not len(ids) or ids.dtype.kind not in "iu"
            or ids.min() < 0 or ids.max() >= len(x)
            or len(np.unique(np.sort(ids, axis=1), axis=0)) != len(ids)):
        raise ValueError("use distinct triangular faces with valid node indices")
    if any(type(v) not in (float, int) or not np.isfinite(v) or v < 0
           for v in (slope_W_m2K_Pa, background_W_m2K)):
        raise ValueError("use nonnegative finite contact slope and background")
    a, b, c = x[ids].transpose(1, 0, 2)
    area = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
    if np.any(area <= 0):
        raise ValueError("degenerate contact triangle")
    blocks = background_W_m2K*area[:, None, None]*(np.eye(3)+1)/12
    for block, values, scale in zip(blocks, p[ids], area):
        for triangle in _positive(values):
            # Barycentric determinant is the subtriangle area fraction.
            weight = scale*abs(np.linalg.det(triangle))*slope_W_m2K_Pa
            for local, w in _rule():
                N = local @ triangle
                block += weight*w*max(0., N @ values)*np.outer(N, N)
    return coo_matrix((blocks.ravel(), (np.repeat(ids, 3), np.tile(ids, (1, 3)).ravel())),
                      shape=(len(x), len(x))).tocsr()
