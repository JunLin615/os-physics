"""Transfer physical SI data within and between right-handed Cartesian frames."""

import numpy as np
from scipy.spatial import cKDTree


def _xyz(value, name):
    a = np.asarray(value, dtype=float)
    if a.ndim != 2 or a.shape[1] != 3 or not len(a) or not np.isfinite(a).all():
        raise ValueError(f"{name} must contain finite xyz triples")
    return a


def _project(points_m, nodes_m, triangles, tolerance_m,
             target_normals=None, max_angle_deg=None, *, candidates=None):
    p = _xyz(points_m, "points_m")
    nodes = _xyz(nodes_m, "nodes_m")
    faces = np.asarray(triangles)
    if (faces.ndim != 2 or faces.shape[1] != 3 or not len(faces)
            or faces.dtype.kind not in "iu" or faces.min() < 0 or faces.max() >= len(nodes)):
        raise ValueError("triangles must be valid zero-based index triples")
    if not np.isfinite(tolerance_m) or tolerance_m < 0:
        raise ValueError("tolerance_m must be finite and nonnegative")

    a, b, c = nodes[faces].transpose(1, 0, 2)
    edges = np.stack([b - a, c - a], axis=2)
    if np.any(np.linalg.cond(edges) > 1e10):
        raise ValueError("degenerate or ill-conditioned triangle")
    inverse = np.linalg.pinv(edges)
    if (target_normals is None) != (max_angle_deg is None):
        raise ValueError("pair target_normals with max_angle_deg")
    if target_normals is not None:
        if not 0 <= max_angle_deg <= 180:
            raise ValueError("max_angle_deg must be in [0, 180]")
        expected = _normals(target_normals, len(p))
        normals = np.cross(b - a, c - a)
        normals /= np.linalg.norm(normals, axis=1, keepdims=True)
        threshold = np.cos(np.radians(max_angle_deg))
    # Every convex combination lies in the ball enclosing the three vertices.
    # Expand for projection distance and roundoff. Sort to retain face-order ties.
    centers = (a + b + c) / 3
    radius = np.linalg.norm(nodes[faces] - centers[:, None], axis=2).max()
    reach = radius + tolerance_m + 32*np.finfo(float).eps*np.abs(nodes).max()
    tree = cKDTree(centers)
    covered, vertices, weights = [], [], []
    missing, distances, selected, rejected, multiple = [], [], [], [], []
    for i, point in enumerate(p):
        ids = np.asarray(sorted(tree.query_ball_point(point, reach)), dtype=int)
        uv = np.einsum("ijk,ik->ij", inverse[ids], point - a[ids])
        bary = np.column_stack([1 - uv.sum(axis=1), uv])
        inside = bary.min(axis=1) >= -1e-12
        np.maximum(bary, 0, out=bary)
        bary /= bary.sum(axis=1, keepdims=True)
        projected = np.einsum("ij,ijk->ik", bary, nodes[faces[ids]])
        d = np.linalg.norm(projected - point, axis=1)
        eligible = inside & (d <= tolerance_m)
        if target_normals is not None and eligible.any():
            eligible &= normals[ids] @ expected[i] >= threshold - 1e-14
            if not eligible.any():
                rejected.append(i)
        if not eligible.any():
            missing.append(i)
            selected.append(None)
            continue
        if candidates is not None:
            candidates.extend(dict(point_index=i, triangle_index=int(ids[k]),
                                   distance_m=float(d[k]), projected_m=projected[k].tolist(),
                                   vertices=faces[ids[k]].tolist(), weights=bary[k].tolist())
                              for k in np.flatnonzero(eligible))
        if eligible.sum() > 1:
            multiple.append(i)
        j = int(np.argmin(np.where(eligible, d, np.inf)))
        covered.append(i)
        vertices.append(faces[ids[j]])
        weights.append(bary[j])
        distances.append(float(d[j]))
        selected.append(int(ids[j]))
    report = dict(covered_indices=covered, uncovered_indices=missing,
                  normal_rejected_indices=rejected, multiple_indices=multiple,
                  triangle_indices=selected, distance_m=distances,
                  max_distance_m=max(distances, default=None), tolerance_m=tolerance_m,
                  point_coverage=len(distances) / len(p))
    return (np.asarray(vertices, dtype=int).reshape(-1, 3),
            np.asarray(weights, dtype=float).reshape(-1, 3), report)


def _power(points_m, power_W, total_W, nodes_m, triangles, tolerance_m=1e-9,
           target_normals=None, max_angle_deg=None):
    w = np.asarray(power_W, dtype=float)
    if w.shape != (len(points_m),) or not np.isfinite(w).all() or np.any(w < 0):
        raise ValueError("power_W requires one finite nonnegative wattage per point")
    if (not np.isfinite(total_W) or total_W < 0
            or not np.isclose(w.sum(), total_W, rtol=1e-10, atol=0)):
        raise ValueError("total_W must agree with the sum of integrated power_W")
    vertices, weights, report = _project(points_m, nodes_m, triangles, tolerance_m,
                                        target_normals, max_angle_deg)
    loads = np.zeros(len(nodes_m))
    np.add.at(loads, vertices, w[report["covered_indices"], None] * weights)
    mapped = float(loads.sum())
    lost = float(w[report["uncovered_indices"]].sum())
    ids = report["covered_indices"]
    shift = None
    if mapped > 0:
        origin = np.asarray(points_m, float)[ids[0]]
        shift = (np.average(np.asarray(nodes_m) - origin, axis=0, weights=loads)
                 - np.average(np.asarray(points_m)[ids] - origin, axis=0, weights=w[ids])).tolist()
    return dict(covered_centroid_shift_m=shift, nodal_power_W=loads.tolist(), mapped_W=mapped, unmapped_W=lost,
                total_W=float(total_W), balance_error_W=float(mapped + lost - total_W),
                **report)


def _footprints(frame, points_m, power_W, total_W, nodes_m, triangles, cell_edges_m,
                tolerance_m=1e-9, coverage_tolerance=1e-10):
    """Integrate constant cell fluxes across receiver triangles without smoothing jumps."""
    from . import overlap

    centers = _xyz(points_m, "points_m")
    nodes = _xyz(nodes_m, "nodes_m")
    edges = _xyz(cell_edges_m, "cell_edges_m")
    if len(edges) != 2:
        raise ValueError("provide two full cell edge vectors in metres")
    area = np.linalg.norm(np.cross(*edges))
    if not 0 < area < np.inf:
        raise ValueError("cell edges must span a finite area")
    w = np.asarray(power_W, float)
    if (w.shape != (len(centers),) or not np.isfinite(w).all() or np.any(w < 0)
            or not np.isfinite(total_W) or total_W < 0
            or not np.isclose(w.sum(), total_W, rtol=1e-10, atol=0)):
        raise ValueError("check nonnegative cell powers and total_W")
    faces = np.asarray(triangles)
    if (faces.ndim != 2 or faces.shape[1] != 3 or not len(faces)
            or faces.dtype.kind not in "iu" or faces.min() < 0 or faces.max() >= len(nodes)):
        raise ValueError("provide valid receiver triangles")
    offsets = .5*np.array([[-1,-1],[1,-1],[1,1],[-1,1]]) @ edges
    corners = (centers[:,None,:] + offsets).reshape(-1,3)
    split = np.array([[0,1,2],[0,2,3]]) + 4*np.arange(len(w))[:,None,None]
    unique, local = np.unique(faces, return_inverse=True)
    report = overlap.solve(frame, dict(nodes_m=corners, triangles=split.reshape(-1,3)),
                           dict(nodes_m=nodes[unique], triangles=local.reshape(-1,3)),
                           flux_W_m2=np.repeat(w/area, 4), require_full=False,
                           tolerance_m=tolerance_m, coverage_tolerance=coverage_tolerance)
    a, b = report["a"], report["b"]
    missing = sorted({i//2 for i in a["uncovered_faces"]})
    loads = np.zeros(len(nodes))
    loads[unique] = b["power_W"]
    mapped = float(loads.sum())
    shift = None
    if not missing and mapped > 0:
        shift = (np.average(nodes - centers[0], axis=0, weights=loads)
                 - np.average(centers - centers[0], axis=0, weights=w)).tolist()
    return dict(nodal_power_W=loads.tolist(), mapped_W=mapped, total_W=float(total_W),
                unmapped_W=a["uncovered_W"], balance_error_W=mapped+a["uncovered_W"]-total_W,
                uncovered_indices=missing, covered_centroid_shift_m=shift,
                cell_coverage=np.mean(np.reshape(a["covered_fraction"], (-1,2)), axis=1).tolist(),
                area_m2=report["area_m2"], uncovered_m2=a["uncovered_m2"],
                unilluminated_m2=b["uncovered_m2"], plane_error_m=report["plane_error_m"])


def _force(points_m, forces_N, nodes_m, triangles, tolerance_m=1e-9,
           target_normals=None, max_angle_deg=None):
    """Distribute integrated vector loads to linear triangle vertices."""
    force = _xyz(forces_N, "forces_N")
    if len(force) != len(points_m):
        raise ValueError("provide one force per point")
    vertices, weights, report = _project(points_m, nodes_m, triangles, tolerance_m,
                                         target_normals, max_angle_deg)
    covered = report["covered_indices"]
    loads = np.zeros((len(nodes_m), 3))
    np.add.at(loads, vertices, weights[:, :, None] * force[covered, None, :])
    lost = force[report["uncovered_indices"]]
    moment = np.cross(nodes_m, loads).sum(axis=0)
    original = np.cross(np.asarray(points_m)[covered], force[covered]).sum(axis=0)
    return dict(loads_N=loads.tolist(), mapped_N=loads.sum(axis=0).tolist(),
                unmapped_N=lost.sum(axis=0).tolist(),
                unmapped_norm_sum_N=float(np.linalg.norm(lost, axis=1).sum()),
                balance_error_N=(loads.sum(axis=0) - force[covered].sum(axis=0)).tolist(),
                mapped_moment_Nm=moment.tolist(),
                covered_moment_error_Nm=(moment - original).tolist(), **report)


class _InsufficientSpan(ValueError):
    """The sample layout cannot determine a unique pose."""


def _fit(points_m, displacement_m):
    x = _xyz(points_m, "points_m")
    d = _xyz(displacement_m, "displacement_m")
    if x.shape != d.shape:
        raise ValueError("each reference point needs one displacement")
    center = x.mean(axis=0)
    xc = x - center
    shift = d.mean(axis=0)
    yc = xc + (d - shift)
    r = _rotation(yc.T @ xc)
    t = shift + (np.eye(3) - r) @ center
    residual = yc @ r - xc
    return r, t, residual


def _rotation(covariance):
    u, s, vt = np.linalg.svd(covariance)
    if s[1] <= 1e-12 * s[0]:
        raise _InsufficientSpan("use three or more well-separated noncollinear correspondences")
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    return u @ vt


def _transform(rotation, translation):
    return dict(rotation=rotation.tolist(), translation_m=translation.tolist())


def _normals(normals, count):
    n = _xyz(normals, "normals")
    if len(n) != count or not np.allclose(np.linalg.norm(n, axis=1), 1, rtol=1e-9, atol=0):
        raise ValueError("provide one unit normal per sample in reference axes")
    return n


def _pose(points_m, displacement_m, datum=None, normals=None):
    r, t, residual = _fit(points_m, displacement_m)
    out = _transform(r, t)
    out["residual_m"] = residual.tolist()
    out["rms_m"] = float(np.sqrt(np.mean(np.sum(residual**2, axis=1))))
    if normals is not None:
        n = _normals(normals, len(residual))
        sag = np.sum(n * residual, axis=1)
        out.update(sag_m=sag.tolist(), sag_rms_m=float(np.sqrt(np.mean(sag**2))),
                   sag_pv_m=float(np.ptp(sag)))
    if datum is not None:
        rd, td, rest = _fit(**datum)
        out["datum"] = _transform(rd, td)
        out["datum"]["rms_m"] = float(np.sqrt(np.mean(np.sum(rest**2, axis=1))))
        out["relative"] = _transform(rd.T @ r, rd.T @ (t - td))
    return out


def _edge_correction(triangles, ids, weights, d, mid_edges, mid_displacement_m):
    edges = np.asarray(mid_edges)
    mids = _xyz(mid_displacement_m, "mid_displacement_m")
    if (edges.shape != (len(mids), 2) or edges.dtype.kind not in "iu"
            or edges.min() < 0 or edges.max() >= len(d) or np.any(edges[:, 0] == edges[:, 1])):
        raise ValueError("mid_edges needs a valid pair of distinct node indices per midpoint")
    lookup = {tuple(sorted(pair)): i for i, pair in enumerate(edges)}
    if len(lookup) != len(edges):
        raise ValueError("duplicate pair in mid_edges")
    # Lagrange interpolation written as a correction to the linear trace.
    # Validate all selected faces, including any with no query points.
    deviations = mids - d[edges].mean(axis=1)
    correction = np.zeros((len(ids), 3))
    for i, j in ((0, 1), (1, 2), (2, 0)):
        for face in triangles:
            pair = tuple(sorted((face[i], face[j])))
            if pair not in lookup:
                raise ValueError(f"mid_edges missing triangle edge {pair}")
        index = [lookup[tuple(sorted((v[i], v[j])))] for v in ids]
        correction += (4 * weights[:, i] * weights[:, j])[:, None] * deviations[index]
    return correction


def _cell_samples(nodes, triangles, tetrahedra, cell_stress_Pa, candidates):
    """Export every adjacent cell value, including both sides of an internal face."""
    from itertools import combinations

    cells = np.asarray(tetrahedra)
    stress = np.asarray(cell_stress_Pa, dtype=float)
    if (cells.ndim != 2 or cells.shape[1] != 4 or not len(cells)
            or cells.dtype.kind not in "iu" or cells.min() < 0 or cells.max() >= len(nodes)):
        raise ValueError("provide tetrahedra as four valid mesh indices per cell")
    if stress.shape != (len(cells), 6) or not np.isfinite(stress).all():
        raise ValueError("cell_stress_Pa requires six finite components per tetrahedron")
    faces = [tuple(sorted(ids)) for ids in triangles]
    owners = {face: [] for face in faces}
    seen = set()
    for index, ids in enumerate(cells):
        key = tuple(sorted(ids))
        if len(set(key)) != 4 or key in seen:
            raise ValueError("duplicate tetrahedron or repeated vertex")
        seen.add(key)
        for face in combinations(key, 3):
            if face in owners:
                opposite = next(v for v in key if v not in face)
                owners[face].append((index, opposite))
    if any(len(rows) not in (1, 2) for rows in owners.values()):
        raise ValueError("each surface triangle must have one or two adjacent tetrahedra")
    sides = []
    for face, indices in zip(faces, triangles):
        a, b, c = nodes[indices]
        normal = np.cross(b-a, c-a)
        normal /= np.linalg.norm(normal)
        records = []
        signs = set()
        for cell, vertex in owners[face]:
            dot = normal @ (nodes[vertex]-a)
            if not np.isfinite(dot) or dot == 0 or np.sign(dot) in signs:
                raise ValueError("degenerate or overlapping cells at a sampled face")
            signs.add(np.sign(dot))
            outward = -np.sign(dot)*normal
            xx, yy, zz, xy, yz, zx = stress[cell]
            tensor = np.array([[xx, xy, zx], [xy, yy, yz], [zx, yz, zz]])
            records.append(dict(cell=cell, mean_stress_Pa=stress[cell].tolist(),
                                outward=outward.tolist(),
                                mean_stress_times_normal_Pa=(tensor @ outward).tolist()))
        sides.append(records)
    return [dict(**hit, adjacent=sides[hit["triangle_index"]]) for hit in candidates]


def _surface(points_m, nodes_m, triangles, displacement_m=None, temperature_K=None,
             normals=None, datum=None, tolerance_m=1e-9,
             mid_edges=None, mid_displacement_m=None, target_normals=None, max_angle_deg=None,
             tetrahedra=None, cell_stress_Pa=None):
    if (tetrahedra is None) != (cell_stress_Pa is None):
        raise ValueError("pair tetrahedra and cell_stress_Pa")
    candidates = [] if tetrahedra is not None else None
    quadratic = mid_edges is not None or mid_displacement_m is not None
    if quadratic and (mid_edges is None or mid_displacement_m is None or displacement_m is None):
        raise ValueError("quadratic sampling needs displacement_m, mid_edges and mid_displacement_m")
    if displacement_m is None and ((temperature_K is None and candidates is None) or datum is not None):
        raise ValueError("provide displacement_m for pose or temperature_K for sampling")
    ids, weights, out = _project(points_m, nodes_m, triangles, tolerance_m,
                                        target_normals, max_angle_deg, candidates=candidates)
    if candidates is not None:
        out["cell_samples"] = _cell_samples(np.asarray(nodes_m, dtype=float), np.asarray(triangles),
                                            tetrahedra, cell_stress_Pa, candidates)
    vertices = np.asarray(nodes_m, dtype=float)[ids]
    points = np.einsum("ij,ijk->ik", weights, vertices)
    out["projected_m"] = points.tolist()
    if normals is None:
        n = np.cross(vertices[:, 1] - vertices[:, 0], vertices[:, 2] - vertices[:, 0])
        n /= np.linalg.norm(n, axis=1, keepdims=True)
    else:
        n = _normals(normals, len(points_m))[out["covered_indices"]]
    out["normals"] = n.tolist()
    if temperature_K is not None:
        temp = np.asarray(temperature_K, dtype=float)
        if temp.shape != (len(nodes_m),) or not np.isfinite(temp).all() or np.any(temp < 0):
            raise ValueError("temperature_K requires one finite nonnegative kelvin value per node")
        out["temperature_K"] = np.sum(weights * temp[ids], axis=1).tolist()
    if displacement_m is not None:
        d = _xyz(displacement_m, "displacement_m")
        if len(d) != len(nodes_m):
            raise ValueError("provide one displacement_m vector per mesh node")
        sample = np.einsum("ij,ijk->ik", weights, d[ids])
        if quadratic:
            sample += _edge_correction(triangles, ids, weights, d, mid_edges, mid_displacement_m)
        out["displacement_order"] = 2 if quadratic else 1
        out["displacement_m"] = sample.tolist()
        out["deformed_m"] = (points + sample).tolist()
        if len(points) < 3:
            out["pose_error"] = "fewer than three covered points"
        else:
            try:
                out["pose"] = _pose(points, sample, datum, n)
            except _InsufficientSpan as exc:
                out["pose_error"] = str(exc)
    return out


def _rotate_stress(stress_Pa, r):
    """Preserve either the solid solver convention or full symmetric matrices."""
    stress = np.asarray(stress_Pa, dtype=float)
    if not stress.size or not np.isfinite(stress).all():
        raise ValueError("provide finite stress_Pa data")
    packed = stress.ndim == 2 and stress.shape[1] == 6
    if packed:
        # xx, yy, zz, xy, yz, zx in physical shear units.
        stress = stress[:, [0, 3, 5, 3, 1, 4, 5, 4, 2]].reshape(-1, 3, 3)
    elif (stress.ndim != 3 or stress.shape[1:] != (3, 3)
          or not np.allclose(stress, stress.transpose(0, 2, 1), rtol=1e-12, atol=0)):
        raise ValueError("stress_Pa needs six components or a symmetric 3x3 matrix per sample")
    rotated = r @ stress @ r.T
    # Remove roundoff asymmetry, including near-zero transformed shear.
    rotated = 0.5 * rotated + 0.5 * rotated.transpose(0, 2, 1)
    if packed:
        return rotated[:, [0, 1, 2, 0, 1, 2], [0, 1, 2, 1, 2, 0]].tolist()
    return rotated.tolist()


def transform(*, frame, target_frame, source, transform_source, rotation, translation_m,
              points_m=None, vectors=None, vector_unit=None, stress_Pa=None):
    """Convert data to target axes. The point convention is target = R @ input + t."""
    if not all(isinstance(s, str) and s.strip()
               for s in (frame, target_frame, source, transform_source)):
        raise ValueError("specify both frames, source and transform_source")
    if frame.strip() == target_frame.strip():
        raise ValueError("use distinct names for input and target frames")
    r = np.asarray(rotation, dtype=float)
    t = np.asarray(translation_m, dtype=float)
    if r.shape != (3, 3) or not np.isfinite(r).all():
        raise ValueError("rotation requires a finite 3x3 matrix")
    if t.shape != (3,) or not np.isfinite(t).all():
        raise ValueError("translation_m requires three finite coordinates")
    error = float(np.linalg.norm(r.T @ r - np.eye(3)))
    det = float(np.linalg.det(r))
    if error > 1e-10 or abs(det - 1) > 1e-10:
        raise ValueError("rotation must be orthogonal with determinant +1")
    if points_m is None and vectors is None and stress_Pa is None:
        raise ValueError("provide points_m, vectors or stress_Pa")
    if vectors is None and vector_unit is not None:
        raise ValueError("vector_unit requires vectors")
    forward = dict(frame=frame, target_frame=target_frame, transform_source=transform_source,
                   **_transform(r, t))
    inverse = dict(frame=target_frame, target_frame=frame,
                   transform_source=f"inverse of {transform_source}", **_transform(r.T, -r.T @ t))
    out = dict(source=source, frame=target_frame, transform=forward, inverse=inverse,
               orthogonality_error=error, determinant=det)
    if points_m is not None:
        out["points_m"] = (_xyz(points_m, "points_m") @ r.T + t).tolist()
    if vectors is not None:
        if not isinstance(vector_unit, str) or not vector_unit.strip():
            raise ValueError("specify vector_unit for vectors")
        out["vectors"] = (_xyz(vectors, "vectors") @ r.T).tolist()
        out["vector_unit"] = vector_unit
    if stress_Pa is not None:
        out["stress_Pa"] = _rotate_stress(stress_Pa, r)
    return out


def solve(*, operation, frame, source, **kwargs):
    """Fit motion, map powers or sample surface fields. See docs/transfer.md."""
    if not all(isinstance(s, str) and s.strip() for s in (source, frame)):
        raise ValueError("specify nonempty source and frame identifiers")
    if operation == "instrument":
        from ._instrument import sample
        return dict(source=source, frame=frame, operation=operation, **sample(frame, **kwargs))
    if operation == "transform":
        return dict(operation=operation, **transform(frame=frame, source=source, **kwargs))
    if operation in ("power", "footprints", "force", "surface", "surface_history"):
        if kwargs.pop("mesh_frame", None) != frame:
            raise ValueError("transform points into mesh_frame and supply matching frame names")
        result = {"power": _power, "footprints": lambda **data: _footprints(frame, **data),
                  "surface_history": lambda **data: _surface_history(frame=frame, **data),
                  "force": _force, "surface": _surface}[operation](**kwargs)
    elif operation == "pose":
        result = _pose(**kwargs)
    else:
        raise ValueError("operation must be instrument, power, footprints, force, surface, surface_history, pose or transform")
    return dict(source=source, frame=frame, operation=operation, **result)


def _surface_history(*, frame, nodes_m, times_s, snapshots, history_K, triangles,
                     points_m, datum_nodes=None, tetrahedra=None, normals=None,
                     tolerance_m=1e-9, target_normals=None, max_angle_deg=None):
    """Sample assembly snapshots, pairing thermal and mechanical states by index."""
    x = _xyz(nodes_m, "nodes_m")
    times = np.asarray(times_s, float)
    if (times.ndim != 1 or not len(times) or not np.isfinite(times).all()
            or np.any(np.diff(times) <= 0) or len(history_K) != len(times) or not snapshots):
        raise ValueError("provide snapshots and a thermal history at increasing times_s")
    if datum_nodes is not None:
        if (not isinstance(datum_nodes, list) or len(datum_nodes) < 3
                or any(type(i) is not int or not 0 <= i < len(x) for i in datum_nodes)
                or len(set(datum_nodes)) != len(datum_nodes)):
            raise ValueError("datum_nodes needs three or more distinct mesh node indices")
        _fit(x[datum_nodes], np.zeros((len(datum_nodes), 3)))
    samples = []
    seen = set()
    for snapshot in snapshots:
        i = snapshot["index"]
        if (type(i) is not int or not 0 <= i < len(times) or i in seen
                or times[i] != snapshot["time_s"]):
            raise ValueError("match each unique snapshot index and time to times_s")
        seen.add(i)
        fields = snapshot["structure"]
        if fields["frame"] != frame:
            raise ValueError("snapshot frame differs from mesh_frame")
        d = _xyz(fields["displacement_m"], "displacement_m")
        if d.shape != x.shape:
            raise ValueError("match snapshot and mesh node counts")
        datum = None if datum_nodes is None else dict(points_m=x[datum_nodes],
                                                      displacement_m=d[datum_nodes])
        row = _surface(points_m, x, triangles, displacement_m=d, temperature_K=history_K[i],
                       normals=normals, datum=datum, tolerance_m=tolerance_m,
                       mid_edges=fields.get("mid_edges"),
                       mid_displacement_m=fields.get("mid_displacement_m"),
                       target_normals=target_normals, max_angle_deg=max_angle_deg,
                       tetrahedra=tetrahedra,
                       cell_stress_Pa=None if tetrahedra is None else fields["stress_Pa"])
        samples.append(dict(index=i, time_s=float(times[i]), **row))
    return dict(samples=samples, datum_nodes=datum_nodes)
