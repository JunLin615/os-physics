"""Reassociate planar STEP roles by their registered outward footprints."""
import hashlib
import json
from pathlib import Path

import numpy as np

from . import cad, gmsh


def rebind(reference, step, *, translation_m=None, rotation_axes=None, proposed_groups=None, solid=None,
           size_mm=None, placement=None, expected=None, tolerance_m=1e-10, coverage_tolerance=1e-10):
    """Return new selectors only after verifying every role in a prepared STEP mesh.

    The target inherits the reference placement unless overridden. Apply row axes
    then translations to each reference footprint in the common placed frame.
    """
    if not (0 <= tolerance_m < np.inf and 0 <= coverage_tolerance < 1):
        raise ValueError("check tolerances")
    old = gmsh.read(**reference["mesh"])
    audit = reference["audit"]
    roles = audit["groups"]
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
    users = {}
    for name, shift in shifts.items():
        axes = np.asarray(rotations.get(name, np.eye(3)), float)
        registered = gmsh._place(np.asarray(old["nodes_m"]), old["frame"], axes, shift)
        row = report["roles"][name] = dict(translation_m=shift.tolist(), rotation_axes=axes.tolist(),
                                          within=False,
                                          candidates={}, selected=[], reference=old["patches"][name])
        if any(audit["faces"][k]["type"] != "Plane"
               for k, label in audit["labels"].items() if label == name):
            row["reason"] = "requires planar reference faces"
            continue
        source = dict(old, nodes_m=registered)

        def patch(keys):
            return {name: [tri for key in keys for tri in new["faces"]["face"+key]]}

        def compare(keys):
            return gmsh.compare_patch(source, dict(new, faces=patch(keys)), name,
                                      tolerance_m=tolerance_m, coverage_tolerance=coverage_tolerance)

        for key, spec in faces.items():
            if spec["type"] != "Plane":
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
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as error:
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
