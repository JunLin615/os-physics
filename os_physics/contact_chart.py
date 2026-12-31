"""Conservative history on a non-overlapping material chart of a faceted surface."""
import numpy as np

from . import overlap
from ._embedding import intersections
from .contact_history import _seams


def _geometry(chart_m, xyz_m, pairs):
    n = len(pairs)
    if not n or isinstance(pairs, str) or any(not isinstance(p, str) or not p.strip() for p in pairs):
        raise ValueError("one material partner ID per facet required")
    uv = overlap._array(chart_m, (n, 3, 2), "chart_m")
    xyz = overlap._array(xyz_m, (n, 3, 3), "xyz_m")
    _, inv, area = overlap._surface(uv.reshape(-1, 2), np.arange(n*3).reshape(n, 3), 1)
    grad = inv @ (xyz[:, 1:]-xyz[:, :1])
    if np.any(np.linalg.cond(grad) > 1e8):
        raise ValueError("singular surface embedding")
    _seams(uv, xyz, 1e-12, "surface")
    if intersections(uv, xyz, 1e-12):
        raise ValueError("surface self-intersection")
    # Thin polar factor removes stretch while retaining material spin.
    u, _, v = np.linalg.svd(grad, full_matrices=False)
    axes = u @ v
    return uv, xyz, grad, area, axes, np.cross(axes[:, 0], axes[:, 1])


def _subtract(poly, clip):
    """Emit each outside strip once, passing only the inside to the next edge."""
    for j, end in enumerate(clip):
        start = clip[j-1]
        d = overlap._cross(end-start, poly-start)
        inside, outside = [], []
        for k, s in enumerate(d):
            if d[k-1]*s < 0:
                t = d[k-1]/(d[k-1]-s)
                cut = poly[k-1]+t*(poly[k]-poly[k-1])
                inside.append(cut)
                outside.append(cut)
            if s >= 0:
                inside.append(poly[k])
            if s <= 0:
                outside.append(poly[k])
        if len(outside) >= 3 and min(d) < 0:
            yield np.array(outside)
        if len(inside) < 3 or max(d) <= 0:
            return
        poly = np.array(inside)


def _remaining(tri, cutters):
    polys = [tri]
    for cutter in cutters:
        polys = [part for poly in polys for part in _subtract(poly, cutter)]
    for poly in polys:
        for k in range(2, len(poly)):
            cell = poly[[0, k-1, k]]
            a = overlap._cross(cell[1]-cell[0], cell[2]-cell[0])/2
            if a > 0:
                yield a, cell


def _validate(state, n):
    for name in ("anchor_m", "shear_Pa"):
        overlap._array(state[name], (n, 2), name)
    for name in ("pressure_Pa", "dissipated_J_m2", "enthalpy_J_m2", "slip_m"):
        data = overlap._array(state[name], (n,), name)
        if name != "enthalpy_J_m2" and min(data) < 0:
            raise ValueError("negative contact pressure, work or slip")
    if len(state["open"]) != n or any(type(flag) is not bool for flag in state["open"]):
        raise ValueError("give boolean open history")
    for i, flag in enumerate(state["open"]):
        if flag and (state["pressure_Pa"][i] or any(state["shear_Pa"][i])):
            raise ValueError("open facets must have zero traction")


def solve(reference, rebuilt, state, added_enthalpy_J_m2=None, solid_path=None,
          snapshot_step=None):
    """Intersect material triangles, retaining intensive data per chart area."""
    old, new = _geometry(**reference), _geometry(**rebuilt)
    a, b = old[0], new[0]
    _validate(state, len(a))
    if added_enthalpy_J_m2 is not None:
        added_enthalpy_J_m2 = overlap._array(added_enthalpy_J_m2, (len(b),), "added_enthalpy_J_m2")
    cuts = [[[] for _ in mesh] for mesh in (a, b)]
    coverage = [np.zeros(len(mesh)) for mesh in (a, b)]
    pieces = []
    for i, j in overlap._pairs(a, b.view()):
        for area, tri in overlap._clip(a[i], b[j]):
            pieces.append((i, j, area, tri))
            coverage[0][i] += area
            coverage[1][j] += area
        cuts[0][i].append(b[j])
        cuts[1][j].append(a[i])
    for side, mesh in enumerate((old, new)):
        overlap._coverage(mesh[3], coverage[side], 1e-10)
        for k, tri in enumerate(mesh[0]):
            for area, cell in _remaining(tri, cuts[side][k]):
                if area > mesh[3][k]*1e-14:
                    pieces.append((None, k, area, cell) if side else (k, None, area, cell))
                    coverage[side][k] += area
        if not np.allclose(coverage[side], mesh[3], atol=0, rtol=1e-10):
            raise ValueError("unresolved chart partition")

    ledger = {}
    archive = []
    surface = dict(chart_m=[], xyz_m=[], pairs=[])
    history = {key: [] for key in ("anchor_m", "shear_Pa", "pressure_Pa", "slip_m",
                                   "dissipated_J_m2", "enthalpy_J_m2", "open")}
    provenance = []

    def record(name, mesh, k, tri, area, row):
        uv, xyz, grad, _, axes, normals = mesh
        points = xyz[k, 0]+(tri-uv[k, 0]) @ grad[k]
        force = area*(row["pressure_Pa"]*normals[k]+row["shear_Pa"] @ axes[k])
        entry = ledger.setdefault(name, np.zeros(10))
        entry += np.r_[area, area*row["enthalpy_J_m2"], area*row["dissipated_J_m2"],
                       area*row["open"], force, np.cross(points.mean(axis=0), force)]
        return points

    for i, j, area, tri in pieces:
        kind = ("added" if i is None else "removed" if j is None else
                "common" if reference["pairs"][i] == rebuilt["pairs"][j] else "changed")
        if i is not None:
            row = {key: np.asarray(state[key][i]).tolist() for key in history}
            points = record(kind+"_old", old, i, tri, area, row)
            if kind != "common":
                archive.append(dict(source=i, pair=reference["pairs"][i], kind=kind,
                                    chart_m=tri.tolist(), xyz_m=points.tolist(), state=row))
        if j is None:
            continue
        if kind != "common":
            if i is None and added_enthalpy_J_m2 is None:
                raise ValueError("supply added_enthalpy_J_m2 for newly covered material")
            heat = float(added_enthalpy_J_m2[j]) if i is None else row["enthalpy_J_m2"]
            row = dict(anchor_m=[0., 0.], shear_Pa=[0., 0.], pressure_Pa=0.,
                       slip_m=0., dissipated_J_m2=0., enthalpy_J_m2=heat, open=True)
        points = record(kind+"_new", new, j, tri, area, row)
        surface["chart_m"].append(tri.tolist())
        surface["xyz_m"].append(points.tolist())
        surface["pairs"].append(rebuilt["pairs"][j])
        provenance.append(dict(source=i, target=j, kind=kind))
        for key in history:
            history[key].append(row[key])
    totals = {key: dict(area_m2=float(r[0]), enthalpy_J=float(r[1]), dissipated_J=float(r[2]),
                        open_m2=float(r[3]), force_N=r[4:7].tolist(), moment_Nm=r[7:].tolist())
              for key, r in ledger.items()}
    result = dict(reference=surface, state=history, provenance=provenance, archive=archive,
                  ledger=totals)
    if solid_path is not None:
        result["solid"] = _continue(result, new, **solid_path)
        if snapshot_step is not None:
            result["snapshot"] = _snapshot(solid_path["structure"], result, snapshot_step)
    elif snapshot_step is not None:
        raise ValueError("snapshot_step requires solid_path")
    return result


def _continue(mapped, target, structure, patch, steps, thermal, friction_fraction,
              bulk=None, tolerance_N=1e-8, tolerance_K=1e-7, max_iterations=50, max_coupling=80):
    """Re-equilibrate a rebuilt solid against a platen or paired solid on every material piece."""
    from .surface_contact import _advance, _interfaces

    uv, xyz, _, area, axes, normals = target
    faces = patch["faces"]
    x = np.asarray(structure["nodes_m"], float)
    if (len(faces) != len(uv) or not np.array_equal(x[faces], xyz)
            or patch.get("nonmatching") or "interior_level" in patch):
        raise ValueError("bind each rebuilt triangle in vertex order to one matching patch")
    if thermal.get("times_s") is None:
        raise ValueError("provide transient bulk temperatures")
    storage = law_by_id = None
    ref = thermal["reference_K"]
    if thermal.get("capacity_law") is not None:
        from ._capacity import Law
        spec = thermal["capacity_law"]
        storage = Law(x, np.asarray(structure["tetrahedra"]), np.asarray(structure["material_ids"]),
                      thermal["capacity_J_m3K"], **spec)
        storage.check(np.full(len(x), ref))
        law_by_id = {i: {key: values[i] for key, values in spec.items()}
                     for i in range(len(thermal["capacity_J_m3K"]))}
    if bulk is not None:
        from ._remap import project
        if ("initial_K" in thermal or bulk["frame"] != structure["frame"]
                or set(bulk) != {"nodes_m", "tetrahedra", "material_ids", "temperature_K", "frame"}):
            raise ValueError("use common-frame bulk instead of thermal.initial_K")
        capacity = dict(enumerate(thermal["capacity_J_m3K"]))

        def mesh(obj):
            nodes = np.asarray(obj["nodes_m"], float)
            cells = np.asarray(obj["tetrahedra"])
            regions = obj["material_ids"]
            if (nodes.ndim != 2 or nodes.shape[1] != 3 or not np.isfinite(nodes).all()
                    or cells.shape != (len(regions), 4) or not len(regions)
                    or cells.dtype.kind not in "iu" or cells.min() < 0 or cells.max() >= len(nodes)
                    or any(type(r) is not int or r not in capacity for r in regions)):
                raise ValueError("give tetrahedra and common material IDs for bulk transfer")
            return dict(nodes_m=nodes, tetrahedra=cells, cell_regions=regions)

        transfer = project(mesh(bulk), mesh(structure), bulk["temperature_K"], capacity,
                           ref, 1e-10, law_by_id)
        thermal = dict(thermal, initial_K=transfer["initial_K"])
    data = mapped["state"]
    pieces = [[] for _ in faces]
    for k, entry in enumerate(mapped["provenance"]):
        j = entry["target"]
        coords = np.asarray(mapped["reference"]["chart_m"][k])
        inv = np.linalg.inv(uv[j,1:]-uv[j,0])
        shape = overlap._shape(uv[j], inv, coords)
        fraction = np.linalg.det(shape)
        if fraction <= 0 or shape.min() < -1e-10:
            raise ValueError("unresolved material triangle on solid")
        pieces[j].append((shape, fraction, k))
    partitions = [[(v, f) for v, f, k in group] for group in pieces]
    order = [k for group in pieces for _, _, k in group]
    target_ids = np.array([mapped["provenance"][k]["target"] for k in order])
    law = dict(patch, interior_level=0)
    index, _, direction, _, _, _, points, _ = _interfaces(
        x, structure["tetrahedra"], [law], True, structure["frame"], partitions)
    if not np.allclose(direction, np.repeat(normals[target_ids], 3, axis=0), atol=1e-10, rtol=0):
        raise ValueError("chart normals must point into the solid")
    tangents = axes[target_ids]
    anchors = np.einsum("ij,ijk->ik", np.asarray(data["anchor_m"])[order], tangents)
    reference_area = np.array([area[j]*f for j,g in enumerate(pieces) for _,f,_ in g])
    previous = reference_area @ np.asarray(data["dissipated_J_m2"])[order]
    seed = dict(frame=structure["frame"], sample_m=points, patch_index=index, normal=direction,
                anchor_m=np.repeat(anchors, 3, axis=0), cumulative_J=[float(previous)])
    result = _advance(structure, [law], steps, thermal, partitions=partitions,
                      friction_heat_to_faces=[friction_fraction], contact_state=seed,
                      tolerance_N=tolerance_N, tolerance_K=tolerance_K,
                      max_iterations=max_iterations, max_coupling=max_coupling)
    # Stored surface heat is an independent archive. The bulk initial field
    # already includes any earlier dissipation. Deposit only new slip work.
    cap = np.asarray(result["capacity_J_K"])

    def energy(values):
        temp = np.asarray(values)
        # Exact secant for affine volumetric heat capacity.
        weights = cap if storage is None else storage.at((ref+temp)/2)
        return float(weights @ (temp-ref))

    initial = energy(result["initial_K"])
    result.update(piece_index=np.repeat(order, 3).tolist(), prior_slip_J=float(previous),
                  initial_bulk_J=initial)
    if bulk is not None:
        result["bulk_transfer"] = transfer
    dts = np.diff(thermal["times_s"])
    for row, dt in zip(result["history"], dts):
        row.update(bulk_J=energy(row["temperature_K"]),
                   friction_into_bulk_J=float(dt*sum(row["friction_nodal_W"])),
                   friction_to_support_J=float(dt*row["friction_external_W"]))
    return result


def _snapshot(structure, result, step):
    """Return chart inputs and bulk data after one accepted solid step."""
    from copy import deepcopy

    solid = result["solid"]
    rows = solid["history"]
    if type(step) is not int or not -len(rows) <= step < len(rows):
        raise ValueError("select a solid history step")
    step %= len(rows)
    row = rows[step]
    bulk = {key: deepcopy(structure[key]) for key in
            ("frame", "nodes_m", "tetrahedra", "material_ids")}
    bulk["temperature_K"] = list(row["temperature_K"])
    surface = result["reference"]
    uv, xyz, _, area, axes, _ = _geometry(**surface)
    edges = xyz[:, 1:]-xyz[:, :1]
    ratio = np.linalg.norm(np.cross(edges[:, 0], edges[:, 1]), axis=1)/(2*area)
    pieces = np.asarray(solid["piece_index"])
    previous = result["state"]
    slip = np.sum([r["slip_m"] for r in rows[:step+1]], axis=0)
    work = np.sum([r["slip_work_J"] for r in rows[:step+1]], axis=0)
    reference = dict(chart_m=[], xyz_m=[], pairs=[])
    state = {key: [] for key in previous}
    # The three degree-two samples lie in distinct vertex control areas.
    # Split each control area into two equal triangles for the next overlay.
    eye = np.eye(3)
    for q, k in enumerate(pieces):
        i = q % 3
        j, h = (i+1) % 3, (i+2) % 3
        center = eye.mean(axis=0)
        a = (eye[i]+eye[j])/2
        b = (eye[i]+eye[h])/2
        values = dict(
            anchor_m=(axes[k] @ row["anchor_m"][q]).tolist(),
            shear_Pa=(ratio[k]*(axes[k] @ row["shear_Pa"][q])).tolist(),
            pressure_Pa=float(ratio[k]*row["pressure_Pa"][q]), open=row["state"][q] == "open",
            slip_m=float(previous["slip_m"][k]+slip[q]),
            dissipated_J_m2=float(previous["dissipated_J_m2"][k]+3*work[q]/area[k]),
            enthalpy_J_m2=previous["enthalpy_J_m2"][k])
        for shape in (np.array([eye[i], a, center]), np.array([eye[i], center, b])):
            reference["chart_m"].append((shape @ uv[k]).tolist())
            reference["xyz_m"].append((shape @ xyz[k]).tolist())
            reference["pairs"].append(surface["pairs"][k])
            for key, value in values.items():
                state[key].append(deepcopy(value))
    return dict(reference=reference, state=state, bulk=bulk)


def sample_anchors(points, triangles, anchors, closed):
    """Sample constant or three-control-region anchors on a planar material chart."""
    from scipy.spatial import cKDTree

    selected = np.full(len(points), -1, int)
    result = np.zeros((len(points), 2))
    if not len(points) or not len(triangles):
        return result, selected
    tree = cKDTree(points)
    # Reverse iteration makes the first facet own shared edges.
    for i in reversed(range(len(triangles))):
        tri = triangles[i]
        center = tri.mean(axis=0)
        radius = np.linalg.norm(tri-center, axis=1).max()
        ids = np.asarray(tree.query_ball_point(center, radius), int)
        if not ids.size:
            continue
        # Recovered corners of a roundoff-only clipping sliver may coincide.
        if np.linalg.matrix_rank(tri[1:]-tri[0]) < 2:
            continue
        shape = overlap._shape(tri, np.linalg.inv(tri[1:]-tri[0]), points[ids])
        inside = shape.min(axis=1) >= -1e-10
        ids = ids[inside]
        # Same median partition as _snapshot, without emitting six children.
        source = (3*i+shape[inside].argmax(axis=1) if len(anchors) == 3*len(triangles)
                  else np.full(len(ids), i))
        selected[ids] = np.where(closed[source], source, -1)
        result[ids] = anchors[source]
    return result, selected


def seat_history(snapshot, pair):
    """Extract a single partner in chart coordinates for an aligned xy seat."""
    ref, state = snapshot["reference"], snapshot["state"]
    uv, _, _, area, _, _ = _geometry(**ref)
    _validate(state, len(uv))
    mask = np.array([name == pair for name in ref["pairs"]])
    if not mask.any():
        raise ValueError("unknown chart partner")
    return (uv[mask], np.asarray(state["anchor_m"])[mask],
            ~np.asarray(state["open"])[mask], float(area[mask] @ np.asarray(
                state["dissipated_J_m2"])[mask]))
