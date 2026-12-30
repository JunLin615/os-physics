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


def _loaded_offset(delta, pressure, area, limit, depth):
    """Bound active area and load beyond a material offset on one triangle."""
    squared = (delta*delta).sum(axis=1)
    if squared.max() <= limit*limit:
        return np.zeros((2, 2))
    full = np.array([area, area*pressure.mean()])
    # A separating line tangent to the disk suffices to accept a patch.
    # Equality on an edge of a nonconstant affine map has zero area.
    axis = delta.mean(axis=0)
    norm = np.linalg.norm(axis)
    if norm and (delta @ axis).min() > limit*norm:
        return np.column_stack((full, full))
    if not depth:
        return np.column_stack((np.zeros(2), full))
    # Split the largest offset variation, including rank-one maps.
    length = ((delta-np.roll(delta, -1, axis=0))**2).sum(axis=1)
    i = int(length.argmax())
    j = (i+1) % 3
    total = np.zeros((2, 2))
    for k in (i, j):
        d, p = delta.copy(), pressure.copy()
        d[k], p[k] = (delta[i]+delta[j])/2, (pressure[i]+pressure[j])/2
        total += _loaded_offset(d, p, area/2, limit, depth-1)
    return total


def normal(reference_yz_m, shoe_faces, shoe_xyz_m, platen_faces, platen_xyz_m, kn_Pa_m,
           *, platen_reference_yz_m=None, pair_limit_m=None, pair_depth=12):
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
    if (platen_reference_yz_m is None) != (pair_limit_m is None):
        raise ValueError("supply platen reference coordinates and a pair limit together")
    if pair_limit_m is not None:
        if (type(pair_depth) is not int or not 0 <= pair_depth <= 24
                or type(pair_limit_m) not in (float, int) or not 0 < pair_limit_m < np.inf):
            raise ValueError("positive finite pair limit and integer depth 0 to 24 required")
        y = overlap._array(platen_reference_yz_m, (len(b), 2), "platen_reference_yz_m")
        overlap._surface(y, fb, 1)
        over = np.zeros((2, 2))
        peak = 0.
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
                if pair_limit_m is not None and patch > 0:
                    delta = part @ (N @ x[fa[i]]-M @ y[fb[j]])
                    peak = max(peak, float(np.linalg.norm(delta, axis=1).max()))
                    over += _loaded_offset(delta, values, patch, pair_limit_m, pair_depth)
                loads = patch/12*(values.sum()+values)
                force_a[fa[i]] += loads @ (part @ N)
                force_b[fb[j]] += loads @ (part @ M)
    result = dict(reference_m2=float(ref.sum()), uncovered_m2=float(np.maximum(0., ref-covered).sum()),
                active_m2=float(active), compression_N=float(force_a.sum()),
                shoe_N=force_a.tolist(), platen_N=force_b.tolist())
    if pair_limit_m is not None:
        result["loaded_offset"] = dict(limit_m=pair_limit_m, depth=pair_depth,
                                       supremum_m=peak if active else None,
                                       above_m2=over[0].tolist(), above_N=over[1].tolist())
    return result


def _partition(platen_xyz_m, faces, point_xyz_m, duration_s):
    """Partition one affine vertex step by projected partner and x contact.

    Two endpoint arrays include clearance. Requires a conforming, injective
    yz chart throughout. Use the first incident triangle on a shared edge.
    Floating polynomial roots give candidate times, not verified enclosures.
    """
    from .overlap import _cross

    x, q, ids = np.asarray(platen_xyz_m, float), np.asarray(point_xyz_m, float), np.asarray(faces)
    if (x.ndim != 3 or x.shape[0] != 2 or x.shape[2] != 3 or q.shape != (2, 3)
            or not np.isfinite(x).all() or not np.isfinite(q).all()
            or ids.ndim != 2 or ids.shape[1] != 3 or not len(ids) or ids.dtype.kind not in "iu"
            or ids.min() < 0 or ids.max() >= x.shape[1] or not 0. < duration_s < np.inf):
        raise ValueError("two finite endpoint states, positive duration and valid faces required")

    def determinant(a, b):
        da, db = a[1]-a[0], b[1]-b[0]
        return np.array([_cross(a[0], b[0]), _cross(a[0], db)+_cross(da, b[0]), _cross(da, db)])

    def roots(coeff):
        # A tiny leading coefficient can produce a distant second root
        # and lose digits in the near root of the companion matrix.
        values = []
        for r in np.polynomial.polynomial.polyroots(coeff):
            if r.imag != 0. or not 0. < r.real < 1.:
                continue
            t = float(r.real)
            residual = float(np.polynomial.polynomial.polyval(t, coeff))
            slope = float(np.polynomial.polynomial.polyval(t, np.polynomial.polynomial.polyder(coeff)))
            if slope:
                u = t-residual/slope
                if 0. <= u <= 1. and abs(np.polynomial.polynomial.polyval(u, coeff)) < abs(residual):
                    t = u
            if 0. < t < 1.:
                values.append(t)
        return values

    knots = {0., 1.}
    data = []
    for f in ids:
        v = x[:, f]-q[:, None]
        a, b, c = v[:, :, 1:].transpose(1, 0, 2)
        area = determinant(b-a, c-a)
        if min(np.polynomial.polynomial.polyval(t, area)
               for t in [0., 1., *roots([area[1], 2*area[2]])]) <= 0.:
            raise ValueError("projected face degenerates or turns inside out during step")
        bary = np.array([determinant(b, c), determinant(c, a), determinant(a, b)])
        depth = np.zeros(4)
        for w, (start, stop) in zip(bary, v[:, :, 0].T):
            knots.update(roots(w))
            depth -= np.convolve(w, [start, stop-start])
        knots.update(roots(depth))
        data.append((bary, depth))
    intervals = []
    points = sorted(knots)
    for left, right in zip(points, points[1:]):
        t = (left+right)/2
        owner, active = None, False
        for i, (bary, depth) in enumerate(data):
            if np.all(bary @ [1., t, t*t] >= 0.):
                owner = i
                active = bool(np.polynomial.polynomial.polyval(t, depth) > 0.)
                break
        if intervals and (intervals[-1]["face"], intervals[-1]["active"]) == (owner, active):
            intervals[-1]["end_s"] = float(right*duration_s)
        else:
            intervals.append(dict(start_s=float(left*duration_s), end_s=float(right*duration_s),
                                  face=owner, active=active))
    return intervals, data


def crossings(platen_xyz_m, faces, point_xyz_m, duration_s):
    """Face and contact intervals for affine point and vertex motion in xyz.

    The projected yz chart must stay injective. Supply clearance in the
    coordinates. Floating root estimates can miss near-tangencies.
    """
    return _partition(platen_xyz_m, faces, point_xyz_m, duration_s)[0]


def impulse(platen_xyz_m, faces, point_xyz_m, duration_s, kn_Pa_m, terms=4):
    """Pressure-time integral with a reciprocal-series truncation radius.

    Same assumptions as crossings. Excludes event-location and rounding
    errors. Integrates only covered contact. See outside_s for chart exits.
    """
    if type(terms) is not int or terms < 1 or not 0. < kn_Pa_m < np.inf:
        raise ValueError("positive term count and finite positive stiffness required")
    intervals, data = _partition(platen_xyz_m, faces, point_xyz_m, duration_s)
    # Cubic numerator times (terms-1) powers of a quadratic.
    xi, w = np.polynomial.legendre.leggauss(terms+1)
    value = radius = outside = active = 0.
    for row in intervals:
        length = row["end_s"]-row["start_s"]
        if row["face"] is None:
            outside += length
        if not row["active"]:
            continue
        active += length
        bary, depth = data[row["face"]]
        den = bary.sum(axis=0)
        a, b = row["start_s"]/duration_s, row["end_s"]/duration_s
        ends = [a, b]
        if den[2]:
            ends.append(np.clip(-den[1]/(2*den[2]), a, b))
        sizes = np.polynomial.polynomial.polyval(ends, den)
        lo, hi = sizes.min(), sizes.max()
        if lo <= 0.:
            raise ArithmeticError("unresolved projected area")
        centre = (lo+hi)/2
        rho = (hi-lo)/(hi+lo)
        t = (a+b)/2+xi*((b-a)/2)
        num = np.polynomial.polynomial.polyval(t, depth)
        if num.min() < 0.:
            raise ArithmeticError("unresolved pressure sign in active interval")
        err = 1.-np.polynomial.polynomial.polyval(t, den)/centre
        poly = np.polynomial.polynomial.polyval(err, np.ones(terms))
        scale = kn_Pa_m*length/2
        value += scale*(w @ (num*poly))/centre
        radius += scale*(w @ num)*rho**terms/lo
    return dict(impulse_Pa_s=float(value), radius_Pa_s=float(radius),
                outside_s=outside, active_s=active)
