"""Compare registered static P1 cases at fixed bench locations."""
import numpy as np

from . import gmsh, solve as model


def _probe(mesh, patch, point, tolerance):
    xyz = np.asarray(mesh["nodes_m"])
    for index, face in enumerate(mesh["faces"].get(patch, [])):
        a, b, c = xyz[face]
        v, w = np.linalg.lstsq(np.stack((b-a, c-a), axis=1), point-a, rcond=None)[0]
        weights = np.maximum([1-v-w, v, w], 0.)
        weights /= weights.sum()
        error = float(np.linalg.norm(weights @ xyz[face]-point))
        if error <= tolerance:
            return dict(face=index, nodes=face, tags=np.asarray(mesh["node_tags"])[face].tolist(),
                        weights=weights.tolist(), error_m=error)
    return None


def _settings(case):
    if case.get("order", 1) != 1 or case.get("supports") or case.get("dynamic"):
        raise ValueError("use static P1 fixed_axes cases without additional supports")
    settings = {}
    for key in ("fixed_axes", "pressure_Pa", "traction_Pa"):
        for group, value in (case.get(key) or {}).items():
            settings.setdefault(group, {})[key] = sorted(value) if key == "fixed_axes" else value
    return settings


def solve(reference, rebuilt, observations=None, tolerance_m=1e-10, coverage_tolerance=1e-10,
          solve_fields=False, intended=None, transfer=None):
    """Audit named supports, loads and bench probes before comparing static motion."""
    for value in (tolerance_m, coverage_tolerance):
        if type(value) not in (float, int) or not np.isfinite(value) or value < 0:
            raise ValueError("use finite nonnegative tolerances")
    if coverage_tolerance >= 1 or type(solve_fields) is not bool:
        raise ValueError("give coverage_tolerance < 1, boolean solve_fields and named observations")
    modes = ("initial", "continue", "transport", "projection", "coulomb")
    if transfer is not None and (transfer not in modes or "bodies" not in reference):
        raise ValueError("use initial, continue, transport, projection or coulomb with assemblies")
    if "bodies" in reference or "bodies" in rebuilt:
        from ._assembly_audit import audit
        if observations is not None:
            raise ValueError("put assembly observations inside each import_contact case")
        return audit(reference, rebuilt, tolerance_m, coverage_tolerance, solve_fields,
                     {} if intended is None else intended, transfer)
    if intended is not None or not isinstance(observations, dict):
        raise ValueError("give named observations for static solids, intended is assembly-only")
    cases = dict(reference=reference, rebuilt=rebuilt)
    settings = {k: _settings(v) for k, v in cases.items()}
    meshes = {k: gmsh.read(**v["mesh"]) for k, v in cases.items()}
    frame = meshes["reference"]["frame"]
    if meshes["rebuilt"]["frame"] != frame:
        raise ValueError("register both meshes in the same frame")
    probes = {}
    groups = set(settings["reference"]) | set(settings["rebuilt"])
    for name, spec in observations.items():
        if not isinstance(spec, dict) or set(spec) != {"patch", "point_m"}:
            raise ValueError("give patch and point_m per probe")
        patch, point = spec["patch"], np.asarray(spec["point_m"], float)
        if not isinstance(patch, str) or point.shape != (3,) or not np.isfinite(point).all():
            raise ValueError("give patch name and finite xyz point_m")
        groups.add(patch)
        hits = {k: _probe(mesh, patch, point, tolerance_m) for k, mesh in meshes.items()}
        probes[name] = dict(**spec, **hits, covered=all(hits.values()))
    if not groups:
        raise ValueError("no registered patches to audit")
    patches = {}
    for group in sorted(groups):
        sides = {k: dict(settings=settings[k].get(group, {}),
                         geometry=m["patches"].get(group)) for k,m in meshes.items()}
        row = patches[group] = dict(**sides, within=False)
        if any(side["geometry"] is None for side in sides.values()):
            row["reason"] = "missing patch"
            continue
        try:
            overlap = gmsh.compare_patch(**meshes, patch=group, tolerance_m=tolerance_m,
                                         coverage_tolerance=coverage_tolerance)
        except ValueError as error:
            row["reason"] = str(error)
            continue
        same = sides["reference"]["settings"] == sides["rebuilt"]["settings"]
        row.update(overlap=overlap, within=same and overlap["within"])
    within = all(p["within"] for p in patches.values()) and all(p["covered"] for p in probes.values())
    from ._region_audit import audit as regions
    volumes = regions(meshes, cases, coverage_tolerance)
    within = within and all(row["within"] for row in volumes.values())
    result = dict(frame=frame, within=within, regions=volumes, patches=patches, observations=probes,
                  tolerance_m=tolerance_m, coverage_tolerance=coverage_tolerance, solved=False)
    if solve_fields and within:
        fields = {k: model(gmsh.import_solid(**case)["case"]) for k,case in cases.items()}
        for probe in probes.values():
            values = {}
            for key, field in fields.items():
                hit = probe[key]
                u = np.asarray(field["displacement_m"])[hit["nodes"]]
                values[key] = np.asarray(hit["weights"]) @ u
                hit["displacement_m"] = values[key].tolist()
            probe["change_m"] = (values["rebuilt"]-values["reference"]).tolist()
        result.update(solved=True, fields=fields)
    return result
