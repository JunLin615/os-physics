"""Local STEP to labelled tetrahedra and replayable thermoelastic assemblies."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import tempfile

import numpy as np

from . import gmsh, solve as model
from ._tag_pose import observe as fit_faces


def _match(faces, groups, tolerance_mm, tolerance_mm2):
    if not (0 <= tolerance_mm < np.inf and 0 <= tolerance_mm2 < np.inf):
        raise ValueError("provide finite nonnegative CAD tolerances")
    assigned = {}
    for name, selectors in groups.items():
        if (not re.fullmatch(r"[a-zA-Z][a-zA-Z0-9_-]*", name)
                or name in ("body", "primary") or name.startswith("unused_")
                or not isinstance(selectors, list) or not selectors):
            raise ValueError(f"invalid group or empty selection {name}")
        for spec in selectors:
            hits = [tag for tag, f in faces.items()
                    if f["type"] == spec["type"]
                    and abs(f["area_mm2"]-spec["area_mm2"]) <= tolerance_mm2
                    and all(np.shape(spec[k]) == np.shape(f[k]) and
                            np.max(np.abs(np.subtract(f[k], spec[k]))) <= tolerance_mm
                            for k in ("center_mm", "bounds_mm"))]
            if len(hits) != 1 or hits[0] in assigned:
                raise ValueError(f"review {name}: matching faces {hits}, require one unused face")
            assigned[hits[0]] = name
    return {t: assigned.get(t, f"unused_{t}") for t in faces}


def _imprint(kernel, solid, labels, groups, region, placement, patches):
    """Split the solid boundary by registered planar tools before meshing."""
    occ = kernel.model.occ
    tools, owners = [], []
    names = set(groups)
    for name, spec in patches.items():
        if (not re.fullmatch(r"[a-zA-Z][a-zA-Z0-9_-]*", name)
                or name in groups or name == region or name.startswith("unused_")):
            raise ValueError("give distinct partition names")
        parent = spec["group"]
        if parent not in groups:
            raise ValueError("unknown imprint parent")
        names.discard(parent)
        names.add(name)
        points = np.asarray(spec["nodes_m"])
        if placement is not None:
            points = (points-placement["origin_m"]) @ np.asarray(placement["axes"]).T
        tags = [occ.addPoint(*point) for point in points*1000]
        edges = {}
        for tri in spec["faces"][name]:
            loop = []
            for i,j in zip(tri,tri[1:]+tri[:1]):
                if (i,j) not in edges:
                    edges[i,j] = occ.addLine(tags[i],tags[j])
                    edges[j,i] = -edges[i,j]
                loop.append(edges[i,j])
            tools.append((2,occ.addPlaneSurface([occ.addCurveLoop(loop)])))
            owners.append((parent,name))
    objects = [solid]+[(2,t) for t in labels]
    _, mapped = occ.fragment(objects,tools)
    occ.synchronize()
    volumes = kernel.model.getEntities(3)
    if len(volumes) != 1 or mapped[0] != volumes:
        raise ValueError("partition tools must preserve one solid")
    boundary = set(kernel.model.getBoundary(volumes,oriented=False))
    split = {face:labels[t] for t,children in zip(labels,mapped[1:]) for face in children}
    for (parent,name),children in zip(owners,mapped[len(objects):]):
        for face in children:
            if split.get(face) != parent:
                raise ValueError(f"partition {name} leaves or overlaps its parent")
            split[face] = name
    if set(split) != boundary or set(split.values()) != (set(labels.values())-set(groups)) | names:
        raise ValueError("incomplete partition boundary")
    return volumes[0], {t:name for (_,t),name in split.items()}, names


def _identity(identity, groups, digest):
    """Validate an external instance and role manifest against this STEP revision."""
    if (not isinstance(identity,dict) or set(identity) != {"step_sha256","instance_id","role_ids"}
            or identity["step_sha256"] != digest):
        raise ValueError("supply identity for the selected STEP revision")
    roles = identity["role_ids"]
    if (not groups or not isinstance(roles,dict) or set(roles) != set(groups)
            or any(not isinstance(v,str) or not v.strip()
                   for v in (identity["instance_id"], *roles, *roles.values()))
            or len(set(roles.values())) != len(roles)):
        raise ValueError("give a stable instance ID and a unique persistent ID for each group")
    return dict(identity, role_ids=dict(roles))


def prepare(step, *, groups=None, size_mm=None, frame="part", placement=None,
            tolerance_mm=1e-5, tolerance_mm2=1e-5, expected=None, region="body",
            selected_only=False, solid=None, imprint=None, identity=None):
    """Inspect STEP solids, or select one by signature and mesh its bound faces."""
    import gmsh as kernel

    if kernel.isInitialized():
        raise RuntimeError("run in a separate process from an active Gmsh session")
    data = Path(step).read_bytes()
    kernel.initialize([], readConfigFiles=False, interruptible=False)
    try:
        kernel.option.setNumber("General.Terminal", 0)
        kernel.option.setString("Geometry.OCCTargetUnit", "MM")
        occ = kernel.model.occ
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/"input.step"
            path.write_bytes(data)
            solids = occ.importShapes(str(path))
            occ.synchronize()
            if not solids or any(d != 3 for d, _ in solids):
                raise ValueError("export closed STEP solids")
            audit = dict(step_sha256=hashlib.sha256(data).hexdigest(), gmsh=kernel.__version__)
            if identity is not None:
                if imprint:
                    raise ValueError("persistent IDs require distinct roles without imprint")
                audit["identity"] = _identity(identity, groups, audit["step_sha256"])
            catalog = []
            tree = {}
            for i, entity in enumerate(solids):
                label = kernel.model.getEntityName(*entity)
                node = tree
                for part in label.split("/") if label else ():
                    node = node.setdefault("children", {}).setdefault(part, {})
                node.setdefault("indices", []).append(i)
                signature = dict(label=label, volume_mm3=occ.getMass(*entity),
                                 center_mm=list(occ.getCenterOfMass(*entity)),
                                 bounds_mm=list(occ.getBoundingBox(*entity)))
                faces = {str(t): dict(type=kernel.model.getType(d, t), area_mm2=occ.getMass(d, t),
                                      center_mm=list(occ.getCenterOfMass(d, t)),
                                      bounds_mm=list(occ.getBoundingBox(d, t)))
                         for d, t in kernel.model.getBoundary([entity], oriented=False)}
                catalog.append(dict(solid=signature, faces=faces))
            if solid is None and len(solids) > 1:
                if groups is not None:
                    raise ValueError("select a solid from the STEP catalog")
                return dict(**audit, solids=catalog, tree=tree)
            hits = [i for i, row in enumerate(catalog) if solid is None or row["solid"] == solid]
            if len(hits) != 1:
                raise ValueError("review STEP solid signature: need one exact match")
            index = hits[0]
            selected = catalog[index]
            audit.update(**selected, volume_mm3=selected["solid"]["volume_mm3"],
                         solid_count=len(solids))
            faces = {int(k): v for k, v in selected["faces"].items()}
            if groups is None:
                return audit
            if not groups or size_mm is None or not 0 < size_mm < np.inf:
                raise ValueError("provide CAD groups and positive size_mm")
            labels = _match(faces, groups, tolerance_mm, tolerance_mm2)
            if not re.fullmatch(r"[a-zA-Z][a-zA-Z0-9_-]*", region) or region in labels.values():
                raise ValueError("provide a distinct CAD material region")
            if len(solids) > 1:
                occ.remove([entity for i, entity in enumerate(solids) if i != index], recursive=True)
                occ.synchronize()
            volume, active = solids[index], groups
            if imprint:
                original_labels = labels
                volume, labels, active = _imprint(kernel, volume, labels, groups, region,
                                                  placement, imprint["patches"])
                audit["mesh_groups"] = sorted(active)
                audit["mesh_labels"] = {str(t):v for t,v in labels.items()}
            kernel.model.addPhysicalGroup(3, [volume[1]], name=region)
            for name in sorted(set(labels.values())):
                if selected_only and name not in active:
                    continue
                kernel.model.addPhysicalGroup(2, [t for t in labels if labels[t] == name], name=name)
            kernel.option.setNumber("Mesh.MeshSizeMax", size_mm)
            kernel.option.setNumber("Mesh.MshFileVersion", 2.2)
            kernel.model.mesh.generate(3)
            out = Path(temp)/"part.msh"
            kernel.write(str(out))
            mesh = dict(text=out.read_text(), length_m=.001, frame=frame,
                        placement=placement, expected=expected)
    finally:
        kernel.finalize()
    geo = gmsh.read(**mesh)
    if imprint:
        checks = audit["imprint"] = {}
        for name,spec in imprint["patches"].items():
            check = gmsh.compare_patch(spec,geo,name,tolerance_m=imprint["tolerance_m"],
                                       coverage_tolerance=imprint["coverage_tolerance"])
            if not check["within"]:
                raise ValueError(f"incomplete imprint of {name}")
            checks[name] = dict(check,group=spec["group"],
                                node_tags=np.asarray(geo["node_tags"])[geo["node_sets"][name]].tolist())
    if geo["unlabelled_faces"] and not selected_only:
        raise ValueError("incomplete STEP boundary coverage")
    audit["unlabelled_faces"] = geo["unlabelled_faces"]
    cells = np.asarray(geo["nodes_m"])[geo["tetrahedra"]]
    if imprint:
        labels = original_labels
    audit.update(labels={str(k): v for k,v in labels.items()}, size_mm=size_mm,
                 groups=groups, tolerance_mm=tolerance_mm, tolerance_mm2=tolerance_mm2,
                 mesh_volume_m3=float(np.linalg.det(cells[:, 1:]-cells[:, :1]).sum()/6),
                 nodes=len(geo["nodes_m"]), tetrahedra=len(cells), patches=geo["patches"])
    return dict(mesh=mesh, audit=audit)


def window(nodes_m, faces, lower_m, upper_m, *, ray_direction=None, opaque_faces=None, allow_dark=False,
           pressure_Pa=None, traction_Pa=None):
    """Integrate P1 area weights inside a target-frame box on faceted surfaces."""
    from ._halfplane import clip
    from .base_probe_patch import _pieces
    x = np.asarray(nodes_m, float)
    ids = np.asarray(faces)
    lo, hi = np.asarray(lower_m, float), np.asarray(upper_m, float)
    if (lo.shape != (3,) or hi.shape != (3,) or not np.isfinite([lo, hi]).all()
            or np.any(lo >= hi)):
        raise ValueError("require finite increasing window bounds in metres")
    if (x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all()
            or ids.ndim != 2 or ids.shape[1] != 3 or ids.dtype.kind not in "iu"
            or not ids.size or ids.min() < 0 or ids.max() >= len(x)):
        raise ValueError("provide finite xyz nodes and valid triangles")
    if ray_direction is not None:
        from ._cad_shadow import blockers, visible
        ray = np.asarray(ray_direction, float)
        if ray.shape != (3,) or not 0 < np.linalg.norm(ray) < np.inf:
            raise ValueError("require a finite nonzero ray_direction")
        ray = ray/np.linalg.norm(ray)
        obstacles = blockers(x, faces if opaque_faces is None else opaque_faces, ray)
        projected = np.zeros(len(x))
    elif opaque_faces is not None:
        raise ValueError("opaque_faces require ray_direction")
    forces = None
    if pressure_Pa is not None or traction_Pa is not None:
        if ray_direction is not None or (pressure_Pa is not None and traction_Pa is not None):
            raise ValueError("choose one mechanical load on a nondirectional window")
        if pressure_Pa is not None:
            if type(pressure_Pa) not in (int, float) or not np.isfinite(pressure_Pa):
                raise ValueError("give finite pressure_Pa")
        else:
            traction = np.asarray(traction_Pa, float)
            if traction.shape != (3,) or not np.isfinite(traction).all():
                raise ValueError("give finite xyz traction_Pa")
        forces = np.zeros_like(x)
    weights = np.zeros(len(x))
    areas = []
    for tri in ids:
        a, b, c = x[tri]
        u, v = b-a, c-a
        jacobian = np.linalg.norm(np.cross(u, v))
        if jacobian <= 0:
            raise ValueError("degenerate window triangle")
        if pressure_Pa is not None:
            traction = -pressure_Pa*np.cross(u, v)/jacobian
        polygon = [(0., 0.), (1., 0.), (0., 1.)]
        for offset, du, dv in ((a-lo, u, v), (hi-a, -u, -v)):
            for plane in zip(offset, du, dv):
                if polygon:
                    polygon = clip(polygon, *plane)
        polygons = [polygon]
        if ray_direction is not None:
            cosine = -np.cross(u, v) @ ray/jacobian
            polygons = (visible(polygon, tri, a, u, v, obstacles)
                        if cosine > 32*np.finfo(float).eps and len(polygon) >= 3 else [])
        area = 0.
        for part in polygons:
            for measure, (r, t) in _pieces(part):
                piece = measure*jacobian
                nodal = piece*np.array([1-r-t, r, t])
                weights[tri] += nodal
                if forces is not None:
                    forces[tri] += nodal[:, None]*traction
                if ray_direction is not None:
                    projected[tri] += cosine*nodal
                area += piece
        areas.append(float(area))
    total = weights.sum()
    if total == 0 and allow_dark and ray_direction is not None:
        return dict(ray_direction=ray.tolist(), projected_area_m2=0., projected_centroid_m=None,
                    nodal_projected_area_m2=projected.tolist(), lower_m=lo.tolist(), upper_m=hi.tolist(),
                    area_m2=0., centroid_m=None, face_area_m2=areas, nodal_area_m2=weights.tolist())
    if not total > 0:
        raise ValueError("window misses the selected surface")
    illumination = {}
    if forces is not None:
        illumination.update(nodal_force_N=forces.tolist(), force_N=forces.sum(axis=0).tolist(),
                            moment_Nm=np.cross(x, forces).sum(axis=0).tolist())
    if ray_direction is not None:
        illumination = dict(ray_direction=ray.tolist(), projected_area_m2=float(projected.sum()),
                            projected_centroid_m=(projected @ x/projected.sum()).tolist(),
                            nodal_projected_area_m2=projected.tolist())
    return dict(**illumination, lower_m=lo.tolist(), upper_m=hi.tolist(), area_m2=float(total),
                centroid_m=(weights @ x/total).tolist(), face_area_m2=areas,
                nodal_area_m2=weights.tolist())


def swept_window(start_m, end_m, faces, lower_m, upper_m, *, ray_direction,
                 sweep_intervals, opaque_faces=None):
    """Mean visible P1 area and moments over straight nodal trajectories."""
    start, end = np.asarray(start_m, float), np.asarray(end_m, float)
    if (start.shape != end.shape or start.ndim != 2 or start.shape[1] != 3
            or not np.isfinite(start).all() or not np.isfinite(end).all()):
        raise ValueError("provide matching finite xyz nodes in metres")
    if type(sweep_intervals) is not int or sweep_intervals < 1 or ray_direction is None:
        raise ValueError("use positive integer sweep_intervals and a ray direction")
    mean = dict(face_area_m2=np.zeros(len(faces)), nodal_area_m2=np.zeros(len(start)),
                nodal_projected_area_m2=np.zeros(len(start)))
    area_moment = np.zeros(3)
    projected_moment = np.zeros(3)
    samples = []
    weight = .5/sweep_intervals
    for i in range(sweep_intervals):
        for offset in (-1/np.sqrt(3), 1/np.sqrt(3)):
            fraction = (2*i+1+offset)*weight
            nodes = start+fraction*(end-start)
            row = window(nodes, faces, lower_m, upper_m, ray_direction=ray_direction,
                         opaque_faces=opaque_faces, allow_dark=True)
            for key, value in mean.items():
                value += weight*np.asarray(row[key])
            # Integrate position at the same time as the material shape weights.
            area_moment += weight*(row["nodal_area_m2"] @ nodes)
            projected_moment += weight*(row["nodal_projected_area_m2"] @ nodes)
            samples.append(dict(fraction=float(fraction), weight=weight,
                                projected_area_m2=row["projected_area_m2"],
                                projected_centroid_m=row["projected_centroid_m"]))
    total = float(mean["nodal_area_m2"].sum())
    projected = float(mean["nodal_projected_area_m2"].sum())
    return dict(lower_m=row["lower_m"], upper_m=row["upper_m"], ray_direction=row["ray_direction"],
                area_m2=total, centroid_m=(area_moment/total).tolist() if total else None,
                projected_area_m2=projected,
                projected_centroid_m=(projected_moment/projected).tolist() if projected else None,
                samples=samples, **{k: v.tolist() for k, v in mean.items()})


def _pulse(case, times_s, initial_K, capacity_J_m3K, power_scale=None, snapshot_indices=None):
    sources = case["additional_sources"]
    for name, factors in (power_scale or {}).items():
        if name not in sources:
            raise ValueError(f"power_scale needs an existing powered group: {name}")
        sources[name]["power_scale"] = factors
    if type(initial_K) in (int, float):
        initial_K = [initial_K]*len(case["structure"]["nodes_m"])
    if snapshot_indices is None:
        snapshot_indices = list(range(len(times_s)))
    if not snapshot_indices:
        raise ValueError("select at least one snapshot")
    case.update(times_s=times_s, initial_K=initial_K, capacity_J_m3K=[capacity_J_m3K],
                snapshot_indices=snapshot_indices)


def _digest(packet):
    encoded = json.dumps(packet, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(encoded.encode()).hexdigest()


def bind(step, packet, *, instance, solid=None, report=None):
    """Record an operator-reviewed STEP and Mech observation pair."""
    parts = [part for part in packet["instances"] if part["id"] == instance]
    if len(parts) != 1 or not packet.get("observation_id"):
        raise ValueError("select one observed instance")
    extra = {}
    if solid is not None:
        extra["solid"] = json.loads(json.dumps(solid, allow_nan=False))
    if report is not None:
        entries = [row for row in report["instances"] if row["id"] == instance]
        if (report.get("schema") != "os-mech/assembly-report/1" or report.get("units") != "mm"
                or any(not report.get(k) or report[k] != packet.get(k)
                       for k in ("assembly_id", "pose_id"))
                or len(entries) != 1 or any(entries[0].get(k) != parts[0].get(k)
                                             for k in ("part", "frame"))):
            raise ValueError("review Mech assembly report and observation pose")
        if solid is not None:
            path = parts[0].get("instance_path")
            if (not path or not parts[0].get("part")
                    or solid["label"].split("/")[-len(path)-1:] != [*path, parts[0]["part"]]):
                raise ValueError("review STEP label against Mech instance path and part")
        extra.update(report_sha256=_digest(report), assembly_id=report["assembly_id"],
                     pose_id=report["pose_id"], instance_path=parts[0].get("instance_path"))
    return dict(**extra, step_sha256=hashlib.sha256(Path(step).read_bytes()).hexdigest(),
                packet_sha256=_digest(packet),
                observation_id=packet["observation_id"], instance=instance,
                design_id=parts[0].get("design_id"))


def _check_binding(binding, audit):
    if (binding["step_sha256"] != audit["step_sha256"]
            or (audit.get("solid_count", 1) > 1 or "solid" in binding)
            and binding.get("solid") != audit.get("solid")):
        raise ValueError("review changed STEP or solid before binding")


def solve(step, *, geometry, source, material, fixed_axes, fixed_K, reference_K,
          conductivity_W_mK, datum, observe, power_W=None, baths=None,
          pressure_Pa=None, traction_Pa=None, gravity_m_s2=(0, 0, 0),
          transient=None, binding=None, windows=None):
    """Apply CAD group loads and local heaters and return physical P1 face motion."""
    if geometry.get("region", "body") != "body":
        raise ValueError("use body for single-solid solves")
    prepared = prepare(step, **geometry)
    resolved = _resolve(prepared, source=source, material=material, fixed_axes=fixed_axes,
                        fixed_K=fixed_K, reference_K=reference_K, conductivity_W_mK=conductivity_W_mK,
                        datum=datum, observe=observe, power_W=power_W, baths=baths,
                        pressure_Pa=pressure_Pa, traction_Pa=traction_Pa, gravity_m_s2=gravity_m_s2,
                        transient=transient, binding=binding, windows=windows)
    return _finish(**resolved)


def _resolve(prepared, *, source, material, fixed_axes, fixed_K, reference_K,
             conductivity_W_mK, datum, observe, power_W=None, baths=None,
             pressure_Pa=None, traction_Pa=None, gravity_m_s2=(0, 0, 0),
             transient=None, binding=None, windows=None):
    groups = prepared["audit"].get("mesh_groups", prepared["audit"]["groups"])
    used = (set(fixed_axes) | set(fixed_K) | set(power_W or {}) | set(baths or {})
            | set(pressure_Pa or {}) | set(traction_Pa or {}) | {datum} | set(observe))
    if not isinstance(observe, list) or not observe or used-set(groups):
        raise ValueError("list observations and bind every used group to CAD signatures")
    imported = gmsh.import_solid(mesh=prepared["mesh"], source=source, materials={"body": material},
                                 fixed_axes=fixed_axes, pressure_Pa=pressure_Pa,
                                 traction_Pa=traction_Pa, gravity_m_s2=gravity_m_s2)
    structure = imported["case"]
    structure.pop("kind")
    metadata = structure.pop("metadata")
    faces = imported["faces"]
    temperatures = {}
    for name, temp in fixed_K.items():
        for node in imported["node_sets"][name]:
            if temperatures.setdefault(str(node), temp) != temp:
                raise ValueError("conflicting temperatures at a shared edge")
    sources = {}
    for name, power in (power_W or {}).items():
        area = metadata["patches"][name]["area_m2"]
        sources[name] = dict(surface_flux=dict(faces=faces[name], source=source,
                                               inward_W_m2=power/area))
    case = dict(kind="assembly", structure=structure, fixed_K=temperatures, reference_K=reference_K,
                conductivity_W_mK=[conductivity_W_mK], absorption=None, triangles=[],
                observe=imported["node_sets"][datum], additional_sources=sources, report_cost=True,
                thermal_baths=[dict(faces=faces[name], **bath) for name,bath in (baths or {}).items()],
                metadata=dict(**metadata, cad=prepared["audit"]))
    if windows:
        records = case["metadata"]["windows"] = {}
        for name, spec in windows.items():
            mechanical = {k:spec[k] for k in ("traction_Pa","pressure_Pa") if k in spec}
            if any(v is None for v in mechanical.values()):
                raise ValueError("give a finite mechanical window load")
            spec = {k:v for k,v in spec.items() if k not in mechanical}
            heating = "irradiance_W_m2" in spec or "power_W" in spec
            if mechanical and not heating:
                spec["power_W"] = 0.
            field = "irradiance_W_m2" if "irradiance_W_m2" in spec else "power_W"
            if (set(spec)-{"ray_direction"} != {"group", "lower_m", "upper_m", field}
                    or type(spec[field]) not in (float, int) or not np.isfinite(spec[field])):
                raise ValueError("provide group, lower_m, upper_m and finite power_W or irradiance_W_m2")
            if field == "irradiance_W_m2" and (spec.get("ray_direction") is None or spec[field] < 0):
                raise ValueError("nonnegative irradiance_W_m2 requires ray_direction")
            if name in sources or spec["group"] not in groups:
                raise ValueError("use a distinct source and bound CAD group for each window")
            group = spec["group"]
            illumination = {}
            if spec.get("ray_direction") is not None:
                if prepared["audit"]["unlabelled_faces"]:
                    raise ValueError("directional windows require full boundary coverage")
                illumination = dict(ray_direction=spec["ray_direction"],
                                    opaque_faces=[f for patch in faces.values() for f in patch])
            row = window(structure["nodes_m"], faces[group], spec["lower_m"], spec["upper_m"],
                         **illumination, **mechanical)
            if mechanical:
                forces = np.asarray(row["nodal_force_N"])
                structure["loads_N"] = (forces+structure.get("loads_N", 0.)).tolist()
                row.update(mechanical)
            area = row.get("projected_area_m2", row["area_m2"])
            nodal = row.get("nodal_projected_area_m2", row["nodal_area_m2"])
            if field == "irradiance_W_m2":
                row[field] = spec[field]
                loads = np.asarray(nodal)*spec[field]
                power = area*spec[field]
            else:
                power = spec[field]
                loads = np.asarray(nodal)*(power/area)
            records[name] = dict(row, group=group, power_W=power)
            if not heating:
                continue
            sources[name] = dict(integrated_surface=dict(faces=faces[group], source=source,
                                                         nodal_power_W=loads.tolist()))
    if binding is not None:
        _check_binding(binding, prepared["audit"])
        case["metadata"]["binding"] = binding
    if transient is not None:
        _pulse(case, **transient)
    return dict(case=case, faces=faces, datum=datum, observe=observe)


def _finish(case, faces, datum, observe):
    structure = case["structure"]
    result = model(case)
    history = [result] if "times_s" not in case else [
        dict(row, temperature_K=result["history_K"][row["index"]]) for row in result["snapshots"]]
    frame = structure["frame"]
    surfaces = fit_faces(np.array(structure["nodes_m"]), {("body", k): v for k,v in faces.items()},
                         dict(frame=frame, history=history),
                         {k: dict(face=["body", k], datum=["body", datum]) for k in observe})
    return dict(case=case, result=result, surfaces=surfaces, faces=faces)


def assemble(*, frame, instances, materials, **job):
    """Place STEP instances in a common frame and solve a named contact path."""
    from . import import_contact

    bodies, audits = _instances(frame, instances, materials)
    output = import_contact.solve(frame=frame, bodies=bodies, materials=materials, **job)
    output["case"]["metadata"]["cad_instances"] = audits
    return output


def _instances(frame, instances, materials):
    bodies = {}
    audits = {}

    def place(name, step, geometry, region, fixed_axes, binding=None, **constraints):
        if not name or "/" in name or region not in materials:
            raise ValueError("provide an instance name and a known material region")
        if not geometry.get("groups"):
            raise ValueError("provide CAD face groups for each instance")
        item = prepare(step, frame=frame, region=region, selected_only=True, **geometry)
        audit = item["audit"]
        if binding is not None:
            _check_binding(binding, audit)
        audits[name] = dict(audit, region=region, binding=binding)
        mesh = item["mesh"]
        mesh.pop("frame")
        bodies[name] = dict(mesh=mesh, fixed_axes=fixed_axes, **constraints)

    persistent = set()
    for name, spec in instances.items():
        place(name, **spec)
        if "identity" in audits[name]:
            uid = audits[name]["identity"]["instance_id"]
            if uid in persistent:
                raise ValueError("use distinct persistent instance IDs in an assembly")
            persistent.add(uid)
    return bodies, audits


def return_face(solved, group, packet, *, observation_id, instance, face,
                tolerance_m, max_angle_deg, index=0):
    """Check a Mech observation in the solved frame before releasing deformation."""
    from ._instrument import sample
    from .transfer import _project

    if (not observation_id or packet.get("observation_id") != observation_id
            or packet.get("units") != "mm" or packet.get("coordinates") != "world"
            or packet.get("winding") != "ccw_outward"):
        raise ValueError("require the selected outward world-space Mech observation in mm")
    metadata = solved["case"]["metadata"]
    if "cad_instances" in metadata:
        surface = solved["observations"][group]
        audit = metadata["cad_instances"][surface["face"][0]]
        binding = audit["binding"]
    else:
        surface = solved["surfaces"][group]
        audit = metadata["cad"]
        binding = metadata.get("binding")
    if binding is not None:
        _check_binding(binding, audit)
        if (binding["instance"] != instance
                or binding["packet_sha256"] != _digest(packet)):
            raise ValueError("review changed observation or STEP binding")
    mapped = sample(surface["frame"], packet, instance, face, surface, index, tolerance_m)
    part = next(item for item in packet["instances"] if item["id"] == instance)
    cad_nodes = np.asarray(part["vertices_mm"])/1000
    cad_faces = np.asarray(part["triangles"])[np.asarray(part["triangle_faces"]) == face]
    fe_nodes = np.asarray(surface["points_m"])
    fe_faces = np.asarray(surface["triangles"])

    def check(nodes, triangles, target, other):
        points = nodes[triangles]
        a, b, c = points.transpose(1, 0, 2)
        normals = np.cross(b-a, c-a)
        area = np.linalg.norm(normals, axis=1)/2
        if not np.all(area > 0):
            raise ValueError("need nondegenerate triangles")
        _, _, stats = _project(points.mean(axis=1), target, other, tolerance_m,
                               normals/(2*area[:, None]), max_angle_deg)
        return dict(area_m2=float(area.sum()),
                    sampled_area_m2=float(area[stats["covered_indices"]].sum()), **stats)

    forward = check(cad_nodes, cad_faces, fe_nodes, fe_faces)
    reverse = check(fe_nodes, fe_faces, cad_nodes, cad_faces)
    complete = not any(row["uncovered_indices"] for row in (mapped["mapping"], forward, reverse))
    if not complete:
        mapped.update(render=None, optics=None)
    return dict(**mapped, complete=complete, binding=binding, frame=surface["frame"], group=group,
                step_sha256=audit["step_sha256"], solid=audit.get("solid"),
                versions=packet.get("versions"), design_id=part.get("design_id"),
                max_angle_deg=max_angle_deg, cad_centers=forward, mesh_centers=reverse)


def return_history(solved, packet, selections, *, observation_id, tolerance_m, max_angle_deg):
    """Return synchronized Mech faces and end-of-step illumination for an assembly."""
    if not selections:
        raise ValueError("select at least one observed group")
    steps = solved["result"]["history"]
    if not steps or any(len(solved["observations"][key]["history"]) != len(steps)
                        for key in selections):
        raise ValueError("require synchronized assembly and surface histories")
    history = []
    for index, step in enumerate(steps):
        faces = {}
        for group, selection in selections.items():
            mapped = return_face(solved, group, packet, index=index, observation_id=observation_id,
                                 tolerance_m=tolerance_m, max_angle_deg=max_angle_deg, **selection)
            if mapped["time_s"] != step["time_s"]:
                raise ValueError("check observation and assembly clocks")
            faces[group] = mapped
        history.append(dict(time_s=step["time_s"], faces=faces, windows=step.get("windows", {}),
                            complete=all(row["complete"] for row in faces.values())))
    return dict(history=history, complete=all(row["complete"] for row in history))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step")
    parser.add_argument("job", nargs="?", help="JSON solve inputs, omit for inspection")
    args = parser.parse_args()
    output = prepare(args.step) if not args.job else solve(args.step, **json.loads(Path(args.job).read_text()))
    print(json.dumps(output, allow_nan=False))


if __name__ == "__main__":
    main()
