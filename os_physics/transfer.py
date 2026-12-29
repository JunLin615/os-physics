"""Transfer physical SI data in one right-handed Cartesian frame."""

import numpy as np


def _xyz(value, name):
    a = np.asarray(value, dtype=float)
    if a.ndim != 2 or a.shape[1] != 3 or not len(a) or not np.isfinite(a).all():
        raise ValueError(f"{name} must contain finite xyz triples")
    return a


def _power(points_m, power_W, total_W, nodes_m, triangles, tolerance_m=1e-9):
    p = _xyz(points_m, "points_m")
    nodes = _xyz(nodes_m, "nodes_m")
    faces = np.asarray(triangles)
    if (faces.ndim != 2 or faces.shape[1] != 3 or not len(faces)
            or faces.dtype.kind not in "iu" or faces.min() < 0 or faces.max() >= len(nodes)):
        raise ValueError("triangles must be valid zero-based index triples")
    w = np.asarray(power_W, dtype=float)
    if w.shape != (len(p),) or not np.isfinite(w).all() or np.any(w < 0):
        raise ValueError("power_W requires one finite nonnegative wattage per point")
    if (not np.isfinite(total_W) or total_W < 0
            or not np.isclose(w.sum(), total_W, rtol=1e-10, atol=0)):
        raise ValueError("total_W must agree with the sum of integrated power_W")
    if not np.isfinite(tolerance_m) or tolerance_m < 0:
        raise ValueError("tolerance_m must be finite and nonnegative")

    a, b, c = nodes[faces].transpose(1, 0, 2)
    edges = np.stack([b - a, c - a], axis=2)
    if np.any(np.linalg.cond(edges) > 1e10):
        raise ValueError("degenerate or ill-conditioned triangle")
    inverse = np.linalg.pinv(edges)
    loads = np.zeros(len(nodes))
    missing, distances, selected = [], [], []
    for i, point in enumerate(p):
        # Project orthogonally. Accept only triangle interiors and numerical edge ties.
        uv = np.einsum("ijk,ik->ij", inverse, point - a)
        bary = np.column_stack([1 - uv.sum(axis=1), uv])
        inside = bary.min(axis=1) >= -1e-12
        np.maximum(bary, 0, out=bary)
        bary /= bary.sum(axis=1, keepdims=True)
        projected = np.einsum("ij,ijk->ik", bary, nodes[faces])
        d = np.linalg.norm(projected - point, axis=1)
        d[~inside] = np.inf
        j = int(d.argmin())
        if d[j] > tolerance_m:
            missing.append(i)
            selected.append(None)
            continue
        loads[faces[j]] += w[i] * bary[j]
        distances.append(float(d[j]))
        selected.append(j)
    mapped = float(loads.sum())
    lost = float(w[missing].sum())
    return dict(nodal_power_W=loads.tolist(), mapped_W=mapped, unmapped_W=lost,
                total_W=float(total_W), balance_error_W=float(mapped + lost - total_W),
                uncovered_indices=missing, triangle_indices=selected,
                max_distance_m=max(distances, default=None), tolerance_m=tolerance_m,
                point_coverage=len(distances) / len(p))


def _fit(points_m, displacement_m):
    x = _xyz(points_m, "points_m")
    d = _xyz(displacement_m, "displacement_m")
    if x.shape != d.shape:
        raise ValueError("each reference point needs one displacement")
    center = x.mean(axis=0)
    xc = x - center
    shift = d.mean(axis=0)
    yc = xc + (d - shift)
    u, s, vt = np.linalg.svd(yc.T @ xc)
    if s[1] <= 1e-12 * s[0]:
        raise ValueError("use three or more well-separated noncollinear correspondences")
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    r = u @ vt
    t = shift + (np.eye(3) - r) @ center
    residual = yc @ r - xc
    return r, t, residual


def _transform(rotation, translation):
    return dict(rotation=rotation.tolist(), translation_m=translation.tolist())


def _pose(points_m, displacement_m, datum=None):
    r, t, residual = _fit(points_m, displacement_m)
    out = _transform(r, t)
    out["residual_m"] = residual.tolist()
    out["rms_m"] = float(np.sqrt(np.mean(np.sum(residual**2, axis=1))))
    if datum is not None:
        rd, td, rest = _fit(**datum)
        out["datum"] = _transform(rd, td)
        out["datum"]["rms_m"] = float(np.sqrt(np.mean(np.sum(rest**2, axis=1))))
        out["relative"] = _transform(rd.T @ r, rd.T @ (t - td))
    return out


def solve(*, operation, frame, source, **kwargs):
    """Fit a pose or distribute integrated powers. See docs/transfer.md."""
    if not all(isinstance(s, str) and s.strip() for s in (source, frame)):
        raise ValueError("specify nonempty source and frame identifiers")
    if operation == "power":
        if kwargs.pop("mesh_frame", None) != frame:
            raise ValueError("transform points into mesh_frame and supply matching frame names")
        result = _power(**kwargs)
    elif operation == "pose":
        result = _pose(**kwargs)
    else:
        raise ValueError("operation must be power or pose")
    return dict(source=source, frame=frame, operation=operation, **result)
