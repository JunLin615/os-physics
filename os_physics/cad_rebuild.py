"""Reassociate planar and cylindrical STEP roles by their registered outward footprints."""
import hashlib
import json
from pathlib import Path

import numpy as np

from . import cad, gmsh


def _cylinder(x, triangles, spec, tol):
    """Map a registered cylindrical wall into unwrapped arc length and height."""
    if set(spec)-{"start_radial", "span_rad"} != {"axis_m", "radius_m", "side"}:
        raise ValueError("check cylinder registration keys")
    ends = np.asarray(spec["axis_m"],float)
    radius = spec["radius_m"]
    sign = {"outer":1,"bore":-1}[spec["side"]]
    if (ends.shape != (2,3) or not np.isfinite(ends).all()
            or not tol < radius < np.inf):
        raise ValueError("supply cylinder axis endpoints, radius and side")
    axis = ends[1]-ends[0]
    height = np.linalg.norm(axis)
    if height <= 2*tol:
        raise ValueError("unresolved cylinder height")
    axis /= height
    points = x[triangles]-ends[0]
    z = points @ axis
    radial = points-z[:,:,None]*axis
    error = np.max(np.abs(np.linalg.norm(radial,axis=2)-radius))
    if error > tol or z.min() < -tol or z.max() > height+tol:
        raise ValueError("vertices off the specified wall")
    # Signed angles from each triangle's first vertex, independent of the seam.
    u = radial[:,:1]
    arc = radius*np.arctan2(np.cross(u,radial) @ axis, (u*radial).sum(axis=2))
    if np.any(np.ptp(arc,axis=1) >= np.pi*radius):
        raise ValueError("refine triangles spanning half a revolution")
    area = sign*(arc[:,1]*(z[:,2]-z[:,0])-arc[:,2]*(z[:,1]-z[:,0]))/2
    if np.any(area <= 0):
        raise ValueError("wrong side or folded wall")
    # A full wall can only have free edges at its two ends. Check after
    # combining the CAD faces, allowing internal axial and azimuthal seams.
    edges = np.asarray(triangles)[:,[[0,1],[1,2],[2,0]]].reshape(-1,2)
    unique,counts = np.unique(np.sort(edges,axis=1),axis=0,return_counts=True)
    edges = unique[counts == 1]
    rims = (x[edges]-ends[0]) @ axis
    boundary = ((np.abs(rims) <= tol).all(axis=1) |
                (np.abs(rims-height) <= tol).all(axis=1))
    span = 2*np.pi
    if "span_rad" in spec or "start_radial" in spec:
        start = np.asarray(spec.get("start_radial"), float)
        span = spec.get("span_rad")
        if (start.shape != (3,) or not np.isfinite(start).all() or
                abs(start @ axis) > 1e-12 or abs(start @ start-1) > 1e-12 or
                type(span) not in (int, float) or not 2*tol < span*radius < 2*np.pi*radius-2*tol):
            raise ValueError("give orthogonal unit start_radial and resolved span_rad")
        direction = np.cross(axis, start)
        def angles(p):
            theta = np.arctan2(p @ direction, p @ start)
            return np.where(theta < -tol/radius, theta+2*np.pi, theta)
        theta = angles(radial)
        if (np.any(theta > span+tol/radius) or np.any(np.ptp(theta,axis=1) >= np.pi)):
            raise ValueError("outside registered cylinder sector")
        side = angles(x[edges]-ends[0])
        boundary |= ((np.abs(side)*radius <= tol).all(axis=1) |
                     (np.abs(side-span)*radius <= tol).all(axis=1))
    complete_rims = np.all(boundary) and not np.any(counts > 2)
    return dict(rims_only=bool(complete_rims),chart_m2=float(area.sum()),target_m2=float(span*radius*height),
                radial_error_m=float(error))


def rebind(reference, step, *, translation_m=None, rotation_axes=None, proposed_groups=None, solid=None, identity=None,
           size_mm=None, placement=None, expected=None, cylinders=None, partitions=None, conformal=False, tolerance_m=1e-10, coverage_tolerance=1e-10):
    """Return new selectors only after verifying every role in a prepared STEP mesh.

    The target inherits the reference placement unless overridden. Apply row axes
    then translations to each reference footprint in the common placed frame.
    """
    if not (0 <= tolerance_m < np.inf and 0 <= coverage_tolerance < 1):
        raise ValueError("check tolerances")
    old = gmsh.read(**reference["mesh"])
    audit = reference["audit"]
    if "imprint" in audit:
        raise ValueError("use the original reference for conformal rebuilds")
    if conformal and not partitions:
        raise ValueError("conformal rebuild requires partitions")
    roles = dict(audit["groups"])
    if partitions:
        labels = dict(audit["labels"])
        for group,parts in partitions.items():
            if (group in audit["groups"] or not isinstance(parts,list) or len(parts)<2
                    or len(set(parts))!=len(parts) or not set(parts).issubset(roles.keys() & audit["groups"].keys())):
                raise ValueError("merge distinct original planar roles under a fresh group")
            if group in (cylinders or {}):
                raise ValueError("partitions require planar roles")
            for part in parts:
                del roles[part]
            roles[group] = [face for part in parts for face in audit["groups"][part]]
            labels = {k:group if label in parts else label for k,label in labels.items()}
            old["faces"][group] = [tri for part in parts for tri in old["faces"][part]]
        audit = dict(audit,labels=labels)
        old["patches"] = gmsh._patches(np.asarray(old["nodes_m"]),old["faces"])
    shifts = {} if translation_m is None else translation_m
    rotations = {} if rotation_axes is None else rotation_axes
    if set(rotations)-set(roles):
        raise ValueError("give rotations for known groups")
    if not roles or set(shifts)-set(roles):
        raise ValueError("give translations for known groups")
    shifts = {key: np.asarray(shifts.get(key, [0]*3), float) for key in roles}
    if any(x.shape != (3,) or not np.isfinite(x).all() for x in shifts.values()):
        raise ValueError("use finite xyz translations in metres")
    catalog = cad.prepare(step, solid=solid)
    if "solids" in catalog:
        raise ValueError("select the rebuilt solid explicitly")
    # Temporary unique names retain split faces until we have checked their union.
    faces = catalog["faces"]
    options = dict(size_mm=audit["size_mm"] if size_mm is None else size_mm,
                   frame=old["frame"], placement=old["placement"] if placement is None else placement,
                   solid=catalog["solid"], tolerance_mm=audit["tolerance_mm"],
                   tolerance_mm2=audit["tolerance_mm2"])
    prepared = cad.prepare(step, groups={"face"+k: [v] for k, v in faces.items()}, **options)
    if catalog["step_sha256"] != prepared["audit"]["step_sha256"]:
        raise ValueError("STEP changed during inspection")
    new = gmsh.read(**prepared["mesh"])
    report = dict(frame=old["frame"], reference_sha256=audit["step_sha256"],
                  rebuilt_sha256=catalog["step_sha256"], tolerance_m=tolerance_m,
                  coverage_tolerance=coverage_tolerance, roles={}, within=False, geometry=None)
    if partitions:
        report["partitions"] = partitions
    if "identity" in audit or identity is not None:
        if partitions:
            raise ValueError("persistent IDs require one group per original role")
        try:
            before = cad._identity(audit.get("identity"), roles, audit["step_sha256"])
            after = cad._identity(identity, proposed_groups, catalog["step_sha256"])
            if before["instance_id"] != after["instance_id"]:
                raise ValueError("changed external instance ID")
            names = {uid:k for k,uid in after["role_ids"].items()}
            if set(names) != set(before["role_ids"].values()):
                raise ValueError("changed external role IDs")
        except ValueError as error:
            report["identity_error"] = str(error)
            return report
        # Keep solver inputs in the original namespace. The external names
        # identify proposed selectors only, never evidence of geometry.
        links = {k:names[uid] for k,uid in before["role_ids"].items()}
        proposed_groups = {k:proposed_groups[new_name] for k,new_name in links.items()}
        report["identity"] = dict(reference=before, rebuilt=after, external_names=links)
        options["identity"] = dict(after, role_ids=before["role_ids"])
    proposed = None
    if proposed_groups is not None:
        try:
            if set(proposed_groups) != set(roles):
                raise ValueError("proposed groups must preserve role names")
            proposed = cad._match({int(k): v for k, v in faces.items()}, proposed_groups,
                                  options["tolerance_mm"], options["tolerance_mm2"])
        except ValueError as error:
            report["proposal_error"] = str(error)
    if expected is None:
        expected = reference["mesh"].get("expected")
    if expected and set(expected)-set(roles):
        raise ValueError("expected should check named groups only")
    cylinders = {} if cylinders is None else cylinders
    if set(cylinders)-set(roles):
        raise ValueError("give cylinders for known groups")
    users = {}
    for name, shift in shifts.items():
        axes = np.asarray(rotations.get(name, np.eye(3)), float)
        registered = gmsh._place(np.asarray(old["nodes_m"]), old["frame"], axes, shift)
        row = report["roles"][name] = dict(translation_m=shift.tolist(), rotation_axes=axes.tolist(),
                                          within=False,
                                          candidates={}, selected=[], reference=old["patches"][name])
        wall = cylinders.get(name)
        kind = "Cylinder" if wall is not None else "Plane"
        if any(audit["faces"][k]["type"] != kind
               for k, label in audit["labels"].items() if label == name):
            row["reason"] = f"requires {kind} reference faces"
            continue
        source = dict(old, nodes_m=registered)

        def patch(keys):
            return {name: [tri for key in keys for tri in new["faces"]["face"+key]]}

        if wall is not None:
            row["cylinder"] = wall
            try:
                original = _cylinder(registered,old["faces"][name],wall,tolerance_m)
            except ValueError as error:
                row["reason"] = str(error)
                continue
            row["original_wall"] = original
            if (not original["rims_only"] or
                    abs(original["chart_m2"]/original["target_m2"]-1) > coverage_tolerance):
                row["reason"] = "incomplete reference cylinder"
                continue

        def compare(keys):
            if wall is not None:
                area = _cylinder(np.asarray(new["nodes_m"]),patch(keys)[name],wall,tolerance_m)
                ratio = area["chart_m2"]/area["target_m2"]
                return dict(**area,common_m2=area["chart_m2"],
                            within=area["rims_only"] and abs(ratio-1) <= coverage_tolerance)
            return gmsh.compare_patch(source, dict(new, faces=patch(keys)), name,
                                      tolerance_m=tolerance_m, coverage_tolerance=coverage_tolerance)

        for key, spec in faces.items():
            if spec["type"] != kind:
                continue
            try:
                match = compare([key])
            except ValueError as error:
                row["candidates"][key] = dict(reason=str(error))
                continue
            row["candidates"][key] = match
            if match["common_m2"] > 0:
                row["selected"].append(key)
                users.setdefault(key, []).append(name)
        if proposed is not None:
            row["proposed"] = [str(k) for k, label in proposed.items() if label == name]
            row["agrees"] = set(row["proposed"]) == set(row["selected"])
        if not row["selected"]:
            row["reason"] = "no outward overlap at requested position"
            continue
        try:
            row["coverage"] = compare(row["selected"])
        except ValueError as error:
            row["reason"] = str(error)
            continue
        row["rebuilt"] = gmsh._patches(np.asarray(new["nodes_m"]), patch(row["selected"]))[name]
        if expected and name in expected and not gmsh._check(row["rebuilt"], **expected[name]):
            row["reason"] = "rebuilt patch failed expected geometry"
            continue
        row["within"] = row["coverage"]["within"] and row.get("agrees", True)
    report["conflicts"] = {k: names for k, names in users.items() if len(names) > 1}
    if (not report["conflicts"] and "proposal_error" not in report
            and all(r["within"] for r in report["roles"].values())):
        groups = {name: [faces[k] for k in r["selected"]] for name, r in report["roles"].items()}
        if conformal:
            patches = {}
            for group,parts in partitions.items():
                role = report["roles"][group]
                registered = gmsh._place(np.asarray(old["nodes_m"]),old["frame"],
                                         role["rotation_axes"],role["translation_m"])
                for part in parts:
                    faces_old = old["faces"][part]
                    ids = np.unique(faces_old)
                    patches[part] = dict(group=group, frame=old["frame"],
                                         nodes_m=registered[ids].tolist(),
                                         faces={part:np.searchsorted(ids,faces_old).tolist()})
            options["imprint"] = dict(patches=patches, tolerance_m=tolerance_m,
                                      coverage_tolerance=coverage_tolerance)
            # Union checks were made above. Only child names survive in the mesh.
            if expected:
                expected = {k:v for k,v in expected.items() if k not in partitions}
        report.update(within=True, geometry=dict(options, groups=groups, expected=expected))
    return report


def review(reference, step, jobs, *, shared_mesh=False, **registration):
    """Freeze the role audit and resolved single-solid cases before any solve."""
    if not isinstance(jobs, dict) or not jobs or any(
            not isinstance(k, str) or not k.strip() for k in jobs):
        raise ValueError("provide named CAD jobs")
    audit = rebind(reference, step, **registration)
    if not audit["within"]:
        return dict(audit=audit, sha256=None)
    prepared = cad.prepare(step, **audit["geometry"])
    if prepared["audit"]["step_sha256"] != audit["rebuilt_sha256"]:
        raise ValueError("STEP changed during review")
    cases = {}
    shared = {}
    for name, job in jobs.items():
        resolved = cad._resolve(prepared, **job)
        metadata = resolved["case"]["metadata"]
        patches = metadata["patches"]
        loads = {}
        for role, pressure in metadata["pressure_Pa"].items():
            loads[role] = (-pressure*np.asarray(patches[role]["outward_area_m2"])).tolist()
        for role, traction in metadata["traction_Pa"].items():
            loads[role] = (np.asarray(traction)*patches[role]["area_m2"]).tolist()
        if shared_mesh:
            structure = resolved["case"]["structure"]
            mesh = dict(faces=resolved.pop("faces"),
                        structure={k:structure.pop(k) for k in
                                   ("nodes_m","tetrahedra","material_ids","frame")},
                        metadata={k:metadata.pop(k) for k in
                                  ("node_tags","cell_tags","cad","patches","placement","length_m")})
            if shared and shared["mesh"] != mesh:
                raise ValueError("cases resolve to different meshes")
            shared["mesh"] = mesh
        cases[name] = dict(job=job, surface_force_N=loads, windows=metadata.get("windows", {}),
                           resolved=resolved)
    packet = json.loads(json.dumps(dict(audit=audit, cases=cases, **shared), allow_nan=False))
    return dict(**packet, sha256=cad._digest(packet))


def batch(step, review, *, approved_sha256):
    """Run exactly the reviewed cases. Preserve other results on model errors."""
    packet = json.loads(json.dumps(review, allow_nan=False))
    digest = packet.pop("sha256")
    if (not digest or digest != approved_sha256 or digest != cad._digest(packet)
            or not packet["audit"]["within"]):
        raise ValueError("review the rebuilt roles and load cases before approval")
    if hashlib.sha256(Path(step).read_bytes()).hexdigest() != packet["audit"]["rebuilt_sha256"]:
        raise ValueError("STEP changed after review")
    rows = {}
    for name, selection in packet["cases"].items():
        try:
            resolved = selection["resolved"]
            if "mesh" in packet:
                mesh = packet["mesh"]
                resolved["faces"] = mesh["faces"]
                case = resolved["case"]
                case["structure"].update(mesh["structure"])
                case["metadata"].update(mesh["metadata"])
            output = cad._finish(**resolved)
            if "mesh" in packet:
                output.pop("faces")
                for section in ("structure","metadata"):
                    for key in mesh[section]:
                        output["case"][section].pop(key)
            rows[name] = dict(output=output)
        except (ValueError, KeyError, TypeError, RuntimeError, np.linalg.LinAlgError) as error:
            rows[name] = dict(error=str(error), kind=type(error).__name__)
    shared = {"mesh":packet["mesh"]} if "mesh" in packet else {}
    return dict(approved_sha256=digest, cases=rows, **shared,
                complete=all("output" in row for row in rows.values()))


def expand(batch_result, name):
    """Recover one standalone CAD output from either batch representation."""
    from copy import deepcopy
    output = deepcopy(batch_result["cases"][name]["output"])
    if "mesh" in batch_result:
        mesh = deepcopy(batch_result["mesh"])
        output["faces"] = mesh["faces"]
        for section in ("structure","metadata"):
            output["case"][section].update(mesh[section])
    return output


def _restore_partitions(reference, audit, mesh):
    """Integrate registered old subfaces against the final merged face basis."""
    old = gmsh.read(**reference["mesh"])
    new = gmsh.read(frame=audit["frame"],**mesh)
    recovered = {}
    for group,parts in audit["partitions"].items():
        role = audit["roles"][group]
        xyz = gmsh._place(np.asarray(old["nodes_m"]),old["frame"],
                          role["rotation_axes"],role["translation_m"])
        faces = new["faces"][group]
        ids = np.unique(faces)
        for name in parts:
            row = gmsh.compare_patch(dict(old,nodes_m=xyz),dict(new,faces={name:faces}),name,
                                     tolerance_m=audit["tolerance_m"],
                                     coverage_tolerance=audit["coverage_tolerance"],
                                     flux_W_m2=np.ones(len(xyz)))
            if row["reference_faces"] or row["common_m2"] <= 0:
                raise ValueError(f"incomplete partition {name}")
            areas = np.asarray(row["rebuilt_power_W"])
            weights = areas/areas.sum()
            recovered[name] = dict(group=group,area_m2=row["common_m2"],
                                   centroid_m=(weights @ np.asarray(new["nodes_m"])[ids]).tolist(),
                                   node_tags=row["rebuilt_node_tags"],weights=weights.tolist())
    return recovered


def _partition_stages(stages, audits):
    from copy import deepcopy
    result = deepcopy(stages)
    for stage in result:
        for kind in ("loads","heaters"):
            for load in stage.get(kind,[]):
                body,name = load["face"]
                restored = audits[body].get("restored",{}).get(name)
                if restored:
                    if "face_weights" in load:
                        raise ValueError("partition weights are resolved by review")
                    load.update(face=[body,restored["group"]],face_weights=restored["weights"])
    return result


def review_assembly(*, frame, instances, materials, **job):
    """Rebind all bodies and freeze meshes and named contact inputs together."""
    if not instances or "bodies" in job:
        raise ValueError("give named STEP instances")
    audits, selections = {}, {}
    for name, entry in instances.items():
        spec = dict(entry)
        reference = spec.pop("reference")
        registration = spec.pop("registration", {})
        result = rebind(reference, spec["step"], **registration)
        if result["frame"] != frame or "geometry" in spec:
            raise ValueError("use a common reference frame and geometry from registration")
        audits[name] = result
        if result["within"]:
            geometry = dict(result["geometry"])
            geometry.pop("frame")
            selections[name] = dict(spec, geometry=geometry)
    if len(selections) != len(instances):
        return dict(audits=audits, sha256=None)
    bodies, placed = cad._instances(frame, selections, materials)
    for name, audit in placed.items():
        if audit["step_sha256"] != audits[name]["rebuilt_sha256"]:
            raise ValueError(f"STEP changed during review of {name}")
        if "imprint" in audit:
            instance = bodies[name]
            required = set(instance["fixed_axes"]) | set(instance.get("fixed_K") or {})
            if required-set(audit["mesh_groups"]):
                raise ValueError("use the individual imprinted groups for restraints")
        elif "partitions" in audits[name]:
            audits[name]["restored"] = _restore_partitions(
                instances[name]["reference"],audits[name],bodies[name]["mesh"])
    if job.get("stages") and any("restored" in a for a in audits.values()):
        job["stages"] = _partition_stages(job["stages"],audits)
    # Named inputs may be order-sensitive. Freeze the exact sequence of
    # mapping entries as well as values, including nested stage edits.
    packet = dict(audits=audits, placed=placed,
                  inputs=dict(frame=frame, bodies=bodies, materials=materials, **job))
    packet = json.loads(json.dumps(packet, allow_nan=False))
    return dict(**packet, sha256=_assembly_digest(packet))


def _assembly_digest(packet):
    return hashlib.sha256(json.dumps(packet, allow_nan=False, separators=(",", ":")).encode()).hexdigest()


def run_assembly(steps, review, *, approved_sha256):
    """Verify every STEP and solve the frozen meshes without running Gmsh again."""
    from . import import_contact
    packet = json.loads(json.dumps(review, allow_nan=False))
    digest = packet.pop("sha256")
    if not digest or digest != approved_sha256 or digest != _assembly_digest(packet):
        raise ValueError("check assembly approval and ordered inputs")
    if set(steps) != set(packet["placed"]):
        raise ValueError("provide a STEP path for every reviewed instance")
    for name, path in steps.items():
        if hashlib.sha256(Path(path).read_bytes()).hexdigest() != packet["placed"][name]["step_sha256"]:
            raise ValueError(f"STEP changed after review of {name}")
    result = import_contact.solve(**packet["inputs"])
    result["case"]["metadata"]["cad_instances"] = packet["placed"]
    result["approved_sha256"] = digest
    return result
