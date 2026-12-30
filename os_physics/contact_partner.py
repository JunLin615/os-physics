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


def normal(reference_yz_m, shoe_faces, shoe_xyz_m, platen_faces, platen_xyz_m, kn_Pa_m):
    """Clip common projected P1 triangles and positive x penetration.

    Supply current coordinates with clearance already included. Pressure is
    per undeformed shoe area. Both yz triangulations must wind positively.
    Return positive nodal compressions to apply along -x on the shoe and
    +x on the platen, together with footprint coverage on the shoe.
    """
    from . import overlap
    from .contact_heat import _positive

    a, fa = overlap._mesh(shoe_xyz_m, shoe_faces)
    b, fb = overlap._mesh(platen_xyz_m, platen_faces)
    x = overlap._array(reference_yz_m, (len(a), 2), "reference_yz_m")
    if not 0. < kn_Pa_m < np.inf:
        raise ValueError("positive finite normal stiffness required")
    _, _, ref = overlap._surface(x, fa, 1)
    left, inv_l, area = overlap._surface(a[:, 1:], fa, 1)
    right, inv_r, _ = overlap._surface(b[:, 1:], fb, 1)
    covered = np.zeros_like(ref)
    force_a = np.zeros(len(a))
    force_b = np.zeros(len(b))
    active = 0.
    for i, j in overlap._pairs(left, right):
        for size, tri in overlap._clip(left[i], right[j]):
            N = overlap._shape(left[i], inv_l[i], tri)
            M = overlap._shape(right[j], inv_r[j], tri)
            measure = size*ref[i]/area[i]
            covered[i] += measure
            p = kn_Pa_m*(N @ a[fa[i], 0]-M @ b[fb[j], 0])
            for part in _positive(p):
                patch = measure*abs(np.linalg.det(part))
                active += patch
                # Consistent P1 triangle mass times the three pressures.
                values = np.maximum(0., part @ p)
                loads = patch/12*(values.sum()+values)
                force_a[fa[i]] += loads @ (part @ N)
                force_b[fb[j]] += loads @ (part @ M)
    return dict(reference_m2=float(ref.sum()), uncovered_m2=float(np.maximum(0., ref-covered).sum()),
                active_m2=float(active), compression_N=float(force_a.sum()),
                shoe_N=force_a.tolist(), platen_N=force_b.tolist())
