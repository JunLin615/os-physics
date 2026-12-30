"""Subtetrahedron means conditional on transferred cell temperature moments."""

import numpy as np


def geometry(regions, count):
    if not isinstance(regions, dict) or not regions:
        raise ValueError("supply named thermal_regions")
    for name, region in regions.items():
        if (not isinstance(name, str) or not name or not isinstance(region, dict)
                or set(region) != {"cell", "barycentric"}):
            raise ValueError("each named thermal region needs cell and barycentric")
        j = region["cell"]
        a = np.asarray(region["barycentric"])
        if (type(j) is not int or not 0 <= j < count or a.shape != (4, 4)
                or a.dtype.kind not in "iuf" or not np.isfinite(a).all() or np.any(a < 0.)
                or np.any(abs(a.astype(float).sum(axis=1)-1) > 32*np.finfo(float).eps)):
            raise ValueError("expected a cell index and four internal barycentric vertices")
        a = a/a.astype(float).sum(axis=1, keepdims=True)
        if np.linalg.matrix_rank(a) != 4:
            raise ValueError("unresolved thermal region volume")
        yield name, j, a


def readings(regions, cells, x, records, u, material_ids, laws, means, variance, covariance):
    from .solid import _quadratic_B

    results = {}
    for name, j, a in geometry(regions, len(records)):
        fraction = abs(np.linalg.det(a))
        b = a.mean(axis=0)
        ids, B, D, _, volume = records[j]
        rise = float(means[j])
        residual = float(variance[j])
        # With whole-cell volume normalized to one, the test function
        # 1_region/fraction has squared norm 1/fraction. Remove its
        # constant and (for P2) centred linear projections.
        norm2 = 1/fraction-1
        if covariance is not None:
            vertices = x[np.asarray(cells[j])]
            inv = np.linalg.inv(vertices[1:]-vertices[0]).T
            B = _quadratic_B(np.vstack((-inv.sum(axis=0), inv)), b)
            c = covariance[j]
            rise += 20*(c @ (b-.25))
            residual -= 20*(c @ c)
            norm2 -= 20*((b-.25) @ (b-.25))
        radius = np.sqrt(max(0., residual))*np.sqrt(max(0., norm2))
        alpha = laws[material_ids[j]][0]
        stress = D @ (B @ u[ids]-rise*alpha)
        slope = -(D @ alpha)
        results[name] = dict(cell=j, volume_m3=float(volume*fraction), volume_fraction=float(fraction),
                             centroid_m=(b @ x[np.asarray(cells[j])]).tolist(),
                             rise_K=float(rise), radius_K=float(radius),
                             stress_Pa=stress.tolist(), stress_per_K_Pa=slope.tolist(),
                             radius_Pa=(abs(slope)*radius).tolist())
    return results
