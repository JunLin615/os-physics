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


def _det(a):
    """Signed volume relative to the parent. All rows sum to one."""
    x, y, z = a[1:, :3]-a[0, :3]
    return (x[0]*(y[2]*z[1]-y[1]*z[2])+x[1]*(y[0]*z[2]-y[2]*z[0])
            +x[2]*(y[1]*z[0]-y[0]*z[1]))


def _overlap(a, b):
    from .thermal_overlap import _pieces

    # Express a in b by signed volume ratios, then clip in b while
    # retaining exact coordinates in the common parent for integration.
    divisor = _det(b)
    local = np.empty((4, 4), dtype=object)
    for i in range(4):
        for j in range(4):
            replaced = b.copy()
            replaced[j] = a[i]
            local[i, j] = _det(replaced)/divisor
    return sum(abs(_det(piece)) for piece, _ in _pieces(a, local))


def combinations(groups, regions, values, variance, covariance):
    """Range weighted region readings jointly within each parent cell."""
    from fractions import Fraction

    if not isinstance(groups, dict) or not groups:
        raise ValueError("expected named thermal_region_weights")
    result, geometry_data, cache = {}, {}, {}
    for label, weights in groups.items():
        if (not isinstance(label, str) or not label or not isinstance(weights, dict) or not weights
                or any(k not in values or type(v) not in (int, float) or not np.isfinite(v)
                       for k, v in weights.items())):
            raise ValueError("give finite weights on known thermal regions")
        by_cell = {}
        for k in weights:
            by_cell.setdefault(values[k]["cell"], []).append(k)
            if k not in geometry_data:
                # Exact normalized binary inputs keep zero-width partitions
                # and coincident regions from acquiring a spurious radius.
                a = np.array([[Fraction(float(x)) for x in row]
                              for row in regions[k]["barycentric"]])
                a = a/a.sum(axis=1, keepdims=True)
                geometry_data[k] = a, abs(_det(a)), (a.sum(axis=0)-1)/4
        radius = 0.
        stress_radius = np.zeros(6)
        for j, names in by_cell.items():
            norm2 = Fraction(0)
            for k in names:
                a, f, d = geometry_data[k]
                for l in names:
                    pair = tuple(sorted((k, l)))
                    if pair not in cache:
                        b, g, e = geometry_data[l]
                        volume = f if k == l else _overlap(a, b)
                        cache[pair] = volume/(f*g)-1-(20*(d @ e) if covariance is not None else 0)
                    norm2 += Fraction(weights[k])*Fraction(weights[l])*cache[pair]
            residual = float(variance[j])
            if covariance is not None:
                residual -= 20*(covariance[j] @ covariance[j])
            part = np.sqrt(max(0., residual))*np.sqrt(float(norm2))
            radius += part
            stress_radius += abs(np.asarray(values[names[0]]["stress_per_K_Pa"]))*part
        w = np.asarray(list(weights.values()), float)
        stress = w @ np.asarray([values[k]["stress_Pa"] for k in weights])
        result[label] = dict(rise_K=float(w @ [values[k]["rise_K"] for k in weights]),
                             stress_Pa=stress.tolist(), radius_K=float(radius),
                             radius_Pa=stress_radius.tolist(),
                             separate_radius_K=float(abs(w) @ [values[k]["radius_K"] for k in weights]))
    return result
