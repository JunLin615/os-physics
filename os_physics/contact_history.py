"""Piecewise constant tangential history on one fixed, oriented material plane."""
import numpy as np

from . import overlap


def _patch(cells, bases, pairs):
    triangles = np.asarray(cells, float)
    n = len(triangles)
    if triangles.shape != (n, 3, 2) or not n or not np.isfinite(triangles).all():
        raise ValueError("finite counterclockwise material triangles required")
    axes = np.asarray(bases, float)
    if (axes.shape != (n, 2, 2) or not np.isfinite(axes).all()
            or not np.allclose(axes @ axes.transpose(0, 2, 1), np.eye(2), rtol=0., atol=1e-12)
            or np.any(np.linalg.det(axes) <= 0)):
        raise ValueError("give two right-handed orthonormal row axes per triangle")
    if len(pairs) != n or isinstance(pairs, str) or any(
            not isinstance(p, str) or not p.strip() for p in pairs):
        raise ValueError("one nonempty material pair identifier per triangle required")
    ids = np.arange(3*n).reshape(-1, 3)
    _, _, area = overlap._surface(triangles.reshape(-1, 2), ids, 1)
    return triangles, axes, area


def remap(old_m, new_m, old_axes, new_axes, old_pairs, new_pairs, state, kt_Pa_m,
          tolerance=1e-10):
    """Re-express local two-component shear on intersections with identical material pairs.

    Axes are rows in the common material plane. Each pair ID labels both
    partners and their unchanged contact law. Slip is accumulated length.
    """
    if not 0 < kt_Pa_m < np.inf or not 0 <= tolerance < 1:
        raise ValueError("invalid tangential stiffness or relative coverage tolerance")
    old, a, left = _patch(old_m, old_axes, old_pairs)
    new, b, right = _patch(new_m, new_axes, new_pairs)
    shear, slip, loss = [np.asarray(state[k], float) for k in
                         ("shear_Pa", "slip_m", "dissipated_J_m2")]
    if (shear.shape != (len(old), 2) or slip.shape != left.shape or loss.shape != left.shape
            or not all(np.isfinite(v).all() for v in (shear, slip, loss))
            or min(slip.min(), loss.min()) < 0):
        raise ValueError("need finite local shear and nonnegative slip and loss per old cell")
    source, target, cells, areas, rejected = [], [], [], [], []
    # _pairs treats identical objects as an intra-mesh duplicate search.
    for i, j in overlap._pairs(old, new.view()):
        for area, triangle in overlap._clip(old[i], new[j]):
            if old_pairs[i] != new_pairs[j]:
                rejected.append(dict(source=i, target=j, area_m2=float(area),
                                     triangle_m=triangle.tolist()))
                continue
            source.append(i)
            target.append(j)
            areas.append(area)
            cells.append(triangle.tolist())
    ca = np.bincount(source, weights=areas, minlength=len(old))
    cb = np.bincount(target, weights=areas, minlength=len(new))
    before = overlap._coverage(left, ca, tolerance)
    after = overlap._coverage(right, cb, tolerance)
    plane = np.einsum("ni,nij->nj", shear, a)
    local = np.einsum("nij,nj->ni", b[target], plane[source])
    restored = np.einsum("ni,nij->nj", local, b[target])

    def totals(weights, stress, length, energy):
        return dict(force_N=(weights @ stress).tolist(),
                    stored_J=float(weights @ np.sum(stress**2, axis=1)/(2*kt_Pa_m)),
                    slip_m3=float(weights @ length), dissipated_J=float(weights @ energy))

    row = dict(old=before, new=after, source=source, target=target, rejected=rejected,
               triangles_m=cells, areas_m2=areas, axes=b[target].tolist(),
               pairs=[new_pairs[j] for j in target],
               before=totals(left, plane, slip, loss),
               retained=totals(np.asarray(areas), restored, slip[source], loss[source]),
               state=dict(shear_Pa=local.tolist(), slip_m=slip[source].tolist(),
                          dissipated_J_m2=loss[source].tolist()))
    # Rejected intersections still occupy physical area, so do not count
    # them a second time as missing old material. Retain source-cell weights
    # for subsequent audit without assigning loss or stored shear to a new pair.
    changed = np.zeros_like(left)
    for item in rejected:
        changed[item["source"]] += item["area_m2"]
    overlap._coverage(left, ca+changed, tolerance)
    missing = np.maximum(left-ca-changed, 0.)
    for name, weights in (("changed_pair", changed), ("outside", missing)):
        row[name] = dict(totals(weights, plane, slip, loss), area_m2=float(weights.sum()),
                         source_area_m2=weights.tolist())
    row["area_residual_m2"] = (left-ca-changed-missing).tolist()
    if rejected or before["uncovered_faces"] or after["uncovered_faces"]:
        row["unresolved"] = "changed pair or incomplete material coverage"
    return row


def unload(state, kt_Pa_m, cap_Pa, relative_change_m):
    """Advance each old cell to separation under affine unloading in its local axes."""
    from .surface_contact import _release

    shear, slip, loss = [np.asarray(state[k], float) for k in
                         ("shear_Pa", "slip_m", "dissipated_J_m2")]
    cap = np.asarray(cap_Pa, float)
    motion = np.asarray(relative_change_m, float)
    if (not 0 < kt_Pa_m < np.inf or cap.ndim != 1 or not cap.size
            or shear.shape != (cap.size, 2) or motion.shape != shear.shape
            or slip.shape != cap.shape or loss.shape != cap.shape
            or not all(np.isfinite(x).all() for x in (shear, slip, loss, cap, motion))
            or min(slip.min(), loss.min()) < 0 or np.any(np.linalg.norm(shear, axis=1) > cap)):
        raise ValueError("expected nonnegative history, local motion and shear within the starting cap")
    distance, work = np.array([_release(s, -kt_Pa_m*d, limit, kt_Pa_m)
                               for s, d, limit in zip(shear, motion, cap)]).T
    return dict(shear_Pa=np.zeros_like(shear).tolist(), slip_m=(slip+distance).tolist(),
                dissipated_J_m2=(loss+work).tolist())


def replace_after_release(old_m, new_m, old_axes, new_axes, old_pairs, new_pairs,
                          state, kt_Pa_m, cap_Pa, relative_change_m, tolerance=1e-10,
                          *, release_level=0):
    """Replace changed planar partners after prescribed unloading, leaving matches fixed.

    The changed part of each old triangle follows its own affine path to
    separation. Supply constant or three nodal displacement increments
    per old face in old local axes. New partners start relaxed.
    """
    row = remap(old_m, new_m, old_axes, new_axes, old_pairs, new_pairs,
                state, kt_Pa_m, tolerance)
    old, new = np.asarray(old_m, float), np.asarray(new_m, float)
    src = row["source"]+[part["source"] for part in row["rejected"]]
    dst = row["target"]+[part["target"] for part in row["rejected"]]
    weights = row["areas_m2"]+[part["area_m2"] for part in row["rejected"]]

    def coverage(cells, indices):
        edges = cells[:, 1:]-cells[:, :1]
        areas = overlap._cross(edges[:, 0], edges[:, 1])/2
        return overlap._coverage(areas, np.bincount(indices, weights=weights,
                                                    minlength=len(cells)), tolerance)

    result = dict(partition=row, old=coverage(old, src), new=coverage(new, dst))
    if result["old"]["uncovered_faces"] or result["new"]["uncovered_faces"]:
        return dict(result, unresolved="incomplete geometric coverage")

    # Evaluate fresh increments from zero totals so large archived losses
    # cannot erase a small heat pulse through subtraction.
    cap = np.asarray(cap_Pa, float)
    motion = np.asarray(relative_change_m, float)
    if (cap.shape != (len(old),) or motion.shape not in ((len(old), 2), (len(old), 3, 2))
            or type(release_level) is not int or release_level < 0):
        raise ValueError("provide constant or nodal paths per old triangle and nonnegative release_level")
    changed = src[len(row["source"]):]
    archive = []
    if changed:
        from .surface_contact import _interior
        rule = _interior(release_level) if motion.ndim == 3 else np.full((1, 3), 1./3)
        for part in row["rejected"]:
            i, j = part["source"], part["target"]
            points = rule @ np.asarray(part["triangle_m"])
            left = overlap._shape(old[i], np.linalg.inv(old[i, 1:]-old[i, 0]), points)
            right = overlap._shape(new[j], np.linalg.inv(new[j, 1:]-new[j, 0]), points)
            shear = np.asarray(state["shear_Pa"][i], float)
            initial = dict(shear_Pa=np.tile(shear, (len(rule), 1)),
                           slip_m=np.zeros(len(rule)), dissipated_J_m2=np.zeros(len(rule)))
            path = left @ motion[i] if motion.ndim == 3 else np.tile(motion[i], (len(rule), 1))
            released = unload(initial, kt_Pa_m, np.full(len(rule), cap[i]), path)
            loss = np.asarray(released["dissipated_J_m2"])*(part["area_m2"]/len(rule))
            archive.append(dict(**part, old_pair=old_pairs[i], new_pair=new_pairs[j],
                                old_axes=np.asarray(old_axes[i], float).tolist(),
                                old_shear_Pa=shear.tolist(),
                                cap_Pa=float(cap[i]), relative_change_m=motion[i].tolist(),
                                prior_slip_m=float(state["slip_m"][i]),
                                prior_J=float(state["dissipated_J_m2"][i])*part["area_m2"],
                                release_slip_m=float(np.mean(released["slip_m"])),
                                source_nodal_J=(loss @ left).tolist(),
                                target_nodal_J=(loss @ right).tolist(),
                                release_J=float(loss.sum())))
    zero = [0.]*len(changed)
    refreshed = dict(shear_Pa=row["state"]["shear_Pa"]+[[0., 0.] for _ in changed],
                     slip_m=row["state"]["slip_m"]+zero,
                     dissipated_J_m2=row["state"]["dissipated_J_m2"]+zero)
    cells = row["triangles_m"]+[a["triangle_m"] for a in archive]
    restart = dict(source=src, target=dst, triangles_m=cells, areas_m2=weights,
                   axes=np.asarray(new_axes, float)[dst].tolist(),
                   pairs=[new_pairs[j] for j in dst], state=refreshed)
    return dict(result, archive=archive, restart=restart, release_level=release_level,
                release_J=sum(a["release_J"] for a in archive))


def _tangents(axes, normals):
    a = np.asarray(axes, float)
    if (a.shape != (2, 3) or not np.isfinite(a).all()
            or not np.allclose(a @ a.T, np.eye(2), rtol=0., atol=1e-12)
            or not np.allclose(np.cross(*a), normals, rtol=0., atol=1e-12)):
        raise ValueError("orthonormal tangent rows must cross to the inward normal")
    return a


def _checkpoint(pair, axes, frame, positions, normals, area, params, nodes, temperature, previous=None):
    """Restore only exactly matched material samples. Face order may change."""
    if not isinstance(pair, str) or not pair.strip():
        raise ValueError("identify both material partners")
    basis = _tangents(axes, normals)
    lookup = {tuple(x): i for i, x in enumerate(positions)}
    if len(lookup) != len(area):
        raise ValueError("ambiguous material samples")
    record = dict(pair=pair, frame=frame, axes=basis.tolist(), sample_m=positions.tolist(),
                  nodes_m=nodes.tolist(), weight_m2=area.tolist(), law=params[:5, 0].tolist())
    if previous is None:
        return record, np.zeros_like(normals), np.zeros(nodes.size), np.zeros(1)
    if any(previous.get(k) != record[k] for k in ("pair", "frame", "nodes_m", "law")):
        raise ValueError("changed material pair, frame, nodes or mechanical law")
    if previous.get("temperature_K") != (None if temperature is None else temperature.tolist()):
        raise ValueError("supply saved temperatures as initial_K")
    old = _tangents(previous["axes"], normals)
    points = np.asarray(previous["sample_m"], float)
    if points.shape != positions.shape:
        raise ValueError("changed sample count")
    order = np.array([lookup.get(tuple(x), -1) for x in points])
    if (order.min() < 0 or len(np.unique(order)) != len(area)
            or not np.array_equal(previous["weight_m2"], area[order])):
        raise ValueError("unmatched or duplicate material samples")
    anchor = np.asarray(previous["local_anchor_m"], float)
    u = np.asarray(previous["displacement_m"], float)
    loss = np.asarray(previous["cumulative_slip_work_J"], float)
    if (anchor.shape != (len(area), 2) or u.shape != nodes.shape or loss.shape != (1,)
            or loss[0] < 0 or not all(np.isfinite(v).all() for v in (anchor, u, loss))):
        raise ValueError("invalid saved contact state")
    restored = np.empty_like(normals)
    restored[order] = (anchor @ (old @ basis.T)) @ basis
    return record, restored, u.ravel().copy(), loss.copy()


def _embedding(chart, coordinates):
    """Lift row vectors in a metric material chart into the bench frame."""
    xyz = np.asarray(coordinates, float)
    if xyz.shape != (len(chart), 3, 3) or not np.isfinite(xyz).all():
        raise ValueError("expected three finite xyz vertices per material triangle")
    rows = np.linalg.solve(chart[:, 1:]-chart[:, :1], xyz[:, 1:]-xyz[:, :1])
    if not np.allclose(rows @ rows.transpose(0, 2, 1), np.eye(2), atol=1e-12, rtol=0.):
        raise ValueError("material transport requires isometric triangles without stretch")
    return xyz, rows


def _seams(chart, xyz, tolerance_m, side):
    """Test both endpoints of every shared interval, including hanging nodes."""
    from scipy.spatial import cKDTree

    points = chart.reshape(-1, 2)
    lifted = xyz.reshape(-1, 3)
    tree = cKDTree(points)
    count, worst = 0, 0.
    for i, face in enumerate(chart):
        for j in range(3):
            a, b = face[j-1], face[j]
            edge = b-a
            length = np.linalg.norm(edge)
            # Center on a stored vertex to avoid midpoint rounding at large offsets.
            for k in tree.query_ball_point(a, length+2*tolerance_m):
                if k//3 == i:
                    continue
                t = np.clip((points[k]-a) @ edge/(edge @ edge), 0., 1.)
                if np.linalg.norm((points[k]-a)-t*edge) > tolerance_m:
                    continue
                u, v = xyz[i, j-1], xyz[i, j]
                gap = float(np.linalg.norm((lifted[k]-u)-t*(v-u)))
                if not gap <= tolerance_m:
                    raise ValueError(f"{side} embedding discontinuity between triangles "
                                     f"{i} and {k//3}: {gap} m")
                count += 1
                worst = max(worst, gap)
    return dict(vertex_edge_checks=count, max_gap_m=worst)


def transport(old_m, new_m, old_xyz_m, new_xyz_m, old_axes, new_axes, old_pairs,
              new_pairs, state, kt_Pa_m, tolerance=1e-10, *, seam_tolerance_m=1e-12,
              check_translation=False):
    """Co-rotate history through isometric bending and spin with a shared material chart.

    old_axes and new_axes are local row bases in the chart as in remap.
    Corresponding xyz vertices prescribe each material triangle's orientation.
    Set check_translation for a fixed triangulation translating linearly
    per face. Any touch between relatively moving faces flags the result.
    """
    if not 0 <= seam_tolerance_m < np.inf:
        raise ValueError("expected finite nonnegative seam_tolerance_m")
    row = remap(old_m, new_m, old_axes, new_axes, old_pairs, new_pairs, state, kt_Pa_m, tolerance)
    old, new = np.asarray(old_m, float), np.asarray(new_m, float)
    origin, u = _embedding(old, old_xyz_m)
    destination, v = _embedding(new, new_xyz_m)
    row["seams"] = dict(tolerance_m=seam_tolerance_m,
                        old=_seams(old, origin, seam_tolerance_m, "old"),
                        new=_seams(new, destination, seam_tolerance_m, "new"))
    from ._embedding import intersections
    row["self_intersections"] = dict(old=intersections(old, origin, seam_tolerance_m),
                                     new=intersections(new, destination, seam_tolerance_m))
    if any(row["self_intersections"].values()):
        prior = row.get("unresolved")
        row["unresolved"] = (prior + ", " if prior else "") + "embedding self-intersection"
    if check_translation:
        from ._embedding import translation_contacts
        if not np.array_equal(old, new):
            raise ValueError("translation path requires identical ordered material triangles")
        row["translation_contacts"] = translation_contacts(origin, destination)
        if row["translation_contacts"]:
            prior = row.get("unresolved")
            row["unresolved"] = (prior + ", " if prior else "") + "relative translation contact"
    src, dst = row["source"], row["target"]
    cells = np.asarray(row["triangles_m"]).reshape(-1, 3, 2)
    lifted = destination[dst, :1]+(cells-new[dst, :1]) @ v[dst]
    old_basis = np.asarray(old_axes, float) @ u
    new_basis = np.asarray(new_axes, float) @ v
    stress = np.einsum("ni,nij->nj", np.asarray(state["shear_Pa"], float), old_basis)
    rotated = np.einsum("ni,nij->nj", np.asarray(row["state"]["shear_Pa"]).reshape(-1, 2),
                        new_basis[dst])
    weights = np.asarray(row["areas_m2"])
    row.update(triangles_xyz_m=lifted.tolist(), axes_xyz=new_basis[dst].tolist(),
               shear_xyz_Pa=rotated.tolist(), retained_old_force_xyz_N=(weights @ stress[src]).tolist(),
               retained_new_force_xyz_N=(weights @ rotated).tolist())
    # Archive excluded source states with their separate weights. Source
    # triangles are provenance, not a second mesh to advance in parallel.
    row["excluded"] = []
    for i, (changed, outside) in enumerate(zip(row["changed_pair"]["source_area_m2"],
                                                row["outside"]["source_area_m2"])):
        if changed or outside:
            row["excluded"].append(dict(
                source=i, pair=old_pairs[i], changed_area_m2=changed, outside_area_m2=outside,
                source_triangle_m=old[i].tolist(), source_xyz_m=origin[i].tolist(),
                axes_xyz=old_basis[i].tolist(), shear_xyz_Pa=stress[i].tolist(),
                slip_m=float(state["slip_m"][i]), dissipated_J_m2=float(state["dissipated_J_m2"][i])))
    return row


def release_heat(replacement, faces_a, faces_b, effusivity_a, effusivity_b, *, conversion):
    """Project release heat into two old bodies with matched P1 footprints.

    Face rows follow old material triangle order on both sides. Columns
    correspond to the same material chart vertices even if outward normals
    differ. Supply thermal effusivities in J/(m² K sqrt(s)) per old face.
    conversion is the common fraction of fresh loss deposited as heat.
    """
    if "restart" not in replacement or "unresolved" in replacement:
        raise ValueError("complete replacement required")
    if type(conversion) not in (int, float) or not 0 <= conversion <= 1:
        raise ValueError("conversion fraction must be in [0, 1]")
    n = len(replacement["partition"]["area_residual_m2"])
    faces = [np.asarray(ids) for ids in (faces_a, faces_b)]
    for ids in faces:
        if (ids.shape != (n, 3) or ids.dtype.kind not in "iu" or ids.min() < 0
                or np.any(np.diff(np.sort(ids, axis=1), axis=1) == 0)):
            raise ValueError("three distinct old node indices per face required")
    e = np.asarray([effusivity_a, effusivity_b], float)
    if e.shape != (2, n) or not np.isfinite(e).all() or np.any(e <= 0):
        raise ValueError("positive finite effusivity per old face on both sides required")
    # Compute each fraction directly, retaining a weak side even if the
    # other side rounds to unity. Avoid overflowing the sum of effusivities.
    e = e/e.max(axis=0)
    share = e/e.sum(axis=0)
    source = np.zeros((n, 3))
    for entry in replacement["archive"]:
        source[entry["source"]] += entry["source_nodal_J"]
    sides = []
    for ids, fraction in zip(faces, share):
        nodes, indices = np.unique(ids.ravel(), return_inverse=True)
        loads = np.bincount(indices, weights=(source*(conversion*fraction[:, None])).ravel())
        sides.append(dict(nodes=nodes.tolist(), nodal_J=loads.tolist(),
                          fraction=fraction.tolist(), total_J=float(loads.sum())))
    loss = replacement["release_J"]
    return dict(a=sides[0], b=sides[1], release_J=loss, unconverted_J=(1-conversion)*loss,
                projection_residual_J=conversion*loss-sides[0]["total_J"]-sides[1]["total_J"])
