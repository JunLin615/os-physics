"""Conservative integration on two oppositely oriented coplanar triangle meshes."""
import numpy as np
from scipy.spatial import cKDTree


def _array(values, shape, name):
    data = np.asarray(values, float)
    if data.shape != shape or not np.isfinite(data).all():
        raise ValueError(f"expected finite {name} with shape {shape}")
    return data


def _mesh(nodes_m, triangles):
    x = _array(nodes_m, (len(nodes_m), 3), "nodes_m")
    ids = np.asarray(triangles)
    if (ids.shape != (len(ids), 3) or not len(ids) or ids.dtype.kind not in "iu"
            or ids.min() < 0 or ids.max() >= len(x) or len(np.unique(ids)) != len(x)):
        raise ValueError("use triangles with valid indices covering all patch nodes")
    return x, ids


def _cross(a, b):
    return a[..., 0]*b[..., 1]-a[..., 1]*b[..., 0]


def _clip(subject, target):
    """Clip by inward half-planes in local xy, accepting either target winding."""
    sign = np.sign(_cross(target[1]-target[0], target[2]-target[0]))
    polygon = subject
    for j in range(3):
        origin = target[j-1]
        distance = sign*_cross(target[j]-origin, polygon-origin)
        result = []
        for i, d in enumerate(distance):
            prev = distance[i-1]
            if (prev < 0) != (d < 0):
                t = prev/(prev-d)
                result.append((1.-t)*polygon[i-1]+t*polygon[i])
            if d >= 0:
                result.append(polygon[i])
        if len(result) < 3:
            return
        polygon = np.asarray(result)
    for i in range(2, len(polygon)):
        tri = polygon[[0, i-1, i]]
        area = .5*abs(_cross(tri[1]-tri[0], tri[2]-tri[0]))
        if area > 0:
            yield area, tri


def _pairs(left, right):
    centers = right.mean(axis=1)
    radius = np.linalg.norm(right-centers[:, None, :], axis=2).max()
    tree = cKDTree(centers)
    for i, face in enumerate(left):
        center = face.mean(axis=0)
        reach = radius+np.linalg.norm(face-center, axis=1).max()
        for j in sorted(tree.query_ball_point(center, reach)):
            if left is right and j <= i:
                continue
            other = right[j]
            if np.any(face.max(axis=0) <= other.min(axis=0)) or np.any(other.max(axis=0) <= face.min(axis=0)):
                continue
            yield i, j


def _surface(points, ids, sign):
    triangles = points[ids]
    edges = triangles[:, 1:]-triangles[:, :1]
    areas = sign*.5*_cross(edges[:, 0], edges[:, 1])
    if np.any(areas <= 0) or np.any(np.linalg.cond(edges) > 1e8):
        raise ValueError("use well-shaped triangles with consistent winding and opposing patches")
    for i, j in _pairs(triangles, triangles):
        common = sum(a for a, _ in _clip(triangles[i], triangles[j]))
        if common > 1e-11*min(areas[i], areas[j]):
            raise ValueError(f"overlap within one patch at triangles {i}, {j}")
    return triangles, np.linalg.inv(edges), areas


def _shape(tri, inverse, points):
    local = (points-tri[0]) @ inverse
    return np.column_stack((1-local.sum(axis=1), local))


def _coverage(areas, covered, tolerance):
    missing = areas-covered
    if np.any(missing < -1e-10*areas):
        raise ValueError("excess overlap, check mesh scale and duplicates")
    return dict(area_m2=float(areas.sum()), uncovered_m2=float(np.maximum(missing, 0.).sum()),
                uncovered_faces=np.flatnonzero(missing > tolerance*areas).tolist(),
                covered_fraction=(covered/areas).tolist())


TRIANGLE_RULE = np.eye(3)/2 + 1/6


def _active(values, other):
    """Fractions of a common triangle in each positive region and their intersection."""
    from .contact_heat import _positive
    left = list(_positive(values))
    right = list(_positive(other))
    common = sum(abs(np.linalg.det(part))*abs(np.linalg.det(piece))
                 for part in left for piece in _positive(part @ other))
    return np.array([sum(abs(np.linalg.det(t)) for t in side) for side in (left, right)]
                    + [common])


def _quadratic_load(area, bary, traction):
    """Restrict parent P2 basis to a clipped subtriangle and integrate against P1."""
    i, j = np.triu_indices(3, 1)
    points = np.vstack((bary, (bary[i]+bary[j])/2))
    basis = np.column_stack((points*(2*points-1), 4*points[:, i]*points[:, j]))
    total = traction.sum(axis=0)
    local = np.vstack(((3*traction-total)/60, (2*total-traction[::-1])/15))
    return area*(basis.T @ local)


def solve(frame, a, b, traction_Pa=None, flux_W_m2=None, contact=None,
          tolerance_m=1.e-10, coverage_tolerance=1.e-10, require_full=True, samples=False,
          signed_pressure_Pa=None, area_history=None, b_history=None, quadratic_b=False):
    """Integrate prescribed A-to-B exchange on the common footprint."""
    if not isinstance(frame, str) or not frame.strip():
        raise ValueError("specify one common xyz frame")
    if (not 0 <= coverage_tolerance < 1 or not 0 <= tolerance_m < np.inf
            or type(require_full) is not bool or type(samples) is not bool):
        raise ValueError("check tolerances, require_full and samples")
    if type(quadratic_b) is not bool or (quadratic_b and traction_Pa is None):
        raise ValueError("quadratic_b requires prescribed traction")
    xa, ia = _mesh(**a)
    xb, ib = _mesh(**b)
    o, p, q = xa[ia[0]]
    normal = np.cross(p-o, q-o)
    if np.linalg.norm(normal) == 0:
        raise ValueError("degenerate reference triangle")
    normal /= np.linalg.norm(normal)
    u = (p-o)/np.linalg.norm(p-o)
    plane = np.column_stack((u, np.cross(normal, u)))
    offset = np.max(np.abs((np.vstack((xa, xb))-o) @ normal))
    if offset > tolerance_m:
        raise ValueError("noncoplanar patch vertices exceed tolerance_m")
    ta, inva, area_a = _surface((xa-o) @ plane, ia, 1)
    tb, invb, area_b = _surface((xb-o) @ plane, ib, -1)
    force = np.zeros_like(xa) if traction_Pa is None else _array(traction_Pa, xa.shape, "traction_Pa")
    flux = np.zeros(len(xa)) if flux_W_m2 is None else _array(flux_W_m2, (len(xa),), "flux_W_m2")
    if contact is not None:
        if flux_W_m2 is not None or set(contact) != {"a_K", "b_K", "h_W_m2K"}:
            raise ValueError("provide either flux_W_m2 or contact with a_K, b_K, h_W_m2K")
        left = _array(contact["a_K"], (len(xa),), "a_K")
        right = _array(contact["b_K"], (len(xb),), "b_K")
        h = contact["h_W_m2K"]
        if min(left.min(), right.min()) <= 0 or not 0 <= h < np.inf:
            raise ValueError("need positive temperatures and nonnegative h_W_m2K")
    if signed_pressure_Pa is not None:
        if not isinstance(signed_pressure_Pa, dict) or set(signed_pressure_Pa) != {"a", "b"}:
            raise ValueError("give signed_pressure_Pa for both a and b")
        pa = _array(signed_pressure_Pa["a"], (len(xa),), "a pressure")
        pb = _array(signed_pressure_Pa["b"], (len(xb),), "b pressure")
        active = np.zeros(3)
    if area_history is not None:
        from ._area_time import history, duration
        if not isinstance(area_history, dict) or set(area_history) != {
                "times_s", "signed_pressure_Pa", "window_s"}:
            raise ValueError("area_history requires times_s, signed_pressure_Pa and window_s")
        times, pressure, window = history(**area_history, size=len(xa))
        area_time = estimate = 0.
    if b_history is not None:
        from ._area_time import common_duration
        if area_history is None or not isinstance(b_history, dict) or set(b_history) != {
                "times_s", "signed_pressure_Pa"}:
            raise ValueError("b_history needs area_history and B times_s and signed_pressure_Pa")
        bt, bp, _ = history(**b_history, window_s=window, size=len(xb))
        b_time = shared = b_error = shared_error = 0.
    ca, cb = np.zeros_like(area_a), np.zeros_like(area_b)
    remaining = np.zeros(len(xa))
    np.add.at(remaining, ia, area_a[:, None]/3)
    fa, fb = np.zeros_like(xa), np.zeros_like(xb)
    qa, qb = np.zeros(len(xa)), np.zeros(len(xb))
    if quadratic_b:
        corners = np.zeros_like(xb)
        mids = {}
    quadrature = []
    rule = TRIANGLE_RULE
    for i, j in _pairs(ta, tb):
        for area, tri in _clip(ta[i], tb[j]):
            if signed_pressure_Pa is not None:
                va = _shape(ta[i], inva[i], tri) @ pa[ia[i]]
                vb = _shape(tb[j], invb[j], tri) @ pb[ib[j]]
                active += area*_active(va, vb)
            if area_history is not None:
                values = pressure[:, ia[i]] @ _shape(ta[i], inva[i], tri).T
                seconds, error = duration(times, values, window)
                area_time += area*seconds
                estimate += area*error
                if b_history is not None:
                    other = bp[:, ib[j]] @ _shape(tb[j], invb[j], tri).T
                    seconds, error = duration(bt, other, window)
                    b_time += area*seconds
                    b_error += area*error
                    seconds, error = common_duration(times, values, bt, other, window)
                    shared += area*seconds
                    shared_error += area*error
            if quadratic_b:
                blend = _shape(ta[i], inva[i], tri)
                parent = _shape(tb[j], invb[j], tri)
                nodal = _quadratic_load(area, parent, blend @ force[ia[i]])
                corners[ib[j]] += nodal[:3]
                for pair, value in zip(((0, 1), (0, 2), (1, 2)), nodal[3:]):
                    key = tuple(sorted(ib[j][list(pair)]))
                    if key not in mids:
                        mids[key] = np.zeros(3)
                    mids[key] += value
            points = rule @ tri
            na = _shape(ta[i], inva[i], points)
            nb = _shape(tb[j], invb[j], points)
            ca[i] += area
            cb[j] += area
            remaining[ia[i]] -= (area/3)*na.sum(axis=0)
            df = (area/3)*(na @ force[ia[i]])
            density = (na @ flux[ia[i]] if contact is None else
                       h*(na @ left[ia[i]]-nb @ right[ib[j]]))
            dq = (area/3)*density
            fa[ia[i]] -= na.T @ df
            fb[ib[j]] += nb.T @ df
            qa[ia[i]] -= na.T @ dq
            qb[ib[j]] += nb.T @ dq
            if samples:
                quadrature.append(dict(a_face=i, b_face=j, weight_m2=float(area/3),
                                       a_shape=na.tolist(), b_shape=nb.tolist()))
    report_a = _coverage(area_a, ca, coverage_tolerance)
    report_b = _coverage(area_b, cb, coverage_tolerance)
    if require_full and (report_a["uncovered_faces"] or report_b["uncovered_faces"]):
        raise ValueError("incomplete coverage, inspect both patches with require_full=false")
    moment_a = np.cross(xa, fa).sum(axis=0)
    moment_b = np.cross(xb, fb).sum(axis=0)
    # Integrate the uncovered linear source exactly. Interpolating nodal
    # magnitudes also bounds missed loads when opposite signs would cancel.
    remaining = np.maximum(remaining, 0.)
    report_a.update(uncovered_force_N=(remaining @ force).tolist(),
                    uncovered_force_bound_N=float(remaining @ np.linalg.norm(force, axis=1)))
    if contact is None:
        report_a.update(uncovered_W=float(remaining @ flux),
                        uncovered_bound_W=float(remaining @ np.abs(flux)))
    report_a.update(loads_N=fa.tolist(), power_W=qa.tolist(), moment_Nm=moment_a.tolist())
    report_b.update(loads_N=fb.tolist(), power_W=qb.tolist(), moment_Nm=moment_b.tolist())
    if quadratic_b:
        report_b.update(quadratic_loads_N=corners.tolist(),
                        midpoint_loads_N=[[[int(i), int(j)], value.tolist()]
                                          for (i, j), value in sorted(mids.items())])
    extra = {}
    if area_history is not None:
        covered = float(ca.sum())
        extra["area_history"] = dict(window_s=window.tolist(), covered_m2=covered,
            active_m2_s=float(area_time), quadrature_estimate_m2_s=float(estimate),
            mean_active_m2=float(area_time/(window[1]-window[0])),
            mean_duration_s=float(area_time/covered) if covered else None)
        if b_history is not None:
            a_only, b_only = max(0., area_time-shared), max(0., b_time-shared)
            extra["area_history"].update(b_m2_s=float(b_time), both_m2_s=float(shared),
                a_only_m2_s=float(a_only), b_only_m2_s=float(b_only),
                disagreement_m2_s=float(a_only+b_only),
                disagreement_quadrature_estimate_m2_s=float(estimate+b_error+2*shared_error))
    if signed_pressure_Pa is not None:
        a_area, b_area, both = map(float, active)
        only_a, only_b = max(0., a_area-both), max(0., b_area-both)
        extra["contact_area"] = dict(a_m2=a_area, b_m2=b_area, both_m2=both,
                                     a_only_m2=only_a, b_only_m2=only_b,
                                     disagreement_m2=only_a+only_b)
    return dict(**extra, frame=frame, a=report_a, b=report_b, area_m2=float(ca.sum()),
                normal_a=normal.tolist(), plane_error_m=float(offset),
                balance_W=float(qa.sum()+qb.sum()), balance_N=(fa.sum(axis=0)+fb.sum(axis=0)).tolist(),
                balance_Nm=(moment_a+moment_b).tolist(), samples=quadrature)
