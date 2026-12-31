"""Check registered contact inputs before an optional two-case solve."""
from . import gmsh, import_contact


def _bindings(case):
    for name, body in case["bodies"].items():
        for key in ("fixed_axes", "fixed_K", "foundations"):
            for patch in body.get(key) or {}:
                yield f"bodies/{name}/{key}/{patch}", [name, patch]

    def walk(obj, path):
        if isinstance(obj, list):
            for i, item in enumerate(obj):
                yield from walk(item, f"{path}/{i}")
        if isinstance(obj, dict):
            for key, item in obj.items():
                if key in ("face", "datum", "a", "b") and isinstance(item, list):
                    yield f"{path}/{key}", item
                elif key != "calculations":
                    yield from walk(item, f"{path}/{key}")

    for key in ("pairs", "joints", "baths", "ties", "observations", "beams", "stages", "vibration", "retrace"):
        yield from walk(case.get(key), key)


def _settings(case):
    return dict(case, bodies={name: {k: v for k, v in body.items() if k != "mesh"}
                              for name, body in case["bodies"].items()})


def _changes(a, b, path, intended, output):
    if a == b:
        return
    if path in intended:
        output[path] = dict(reference=a, rebuilt=b, intended=intended[path] == b)
    elif isinstance(a, dict) and isinstance(b, dict):
        for key in sorted(a.keys() | b.keys()):
            if "/" in key or not key:
                raise ValueError("use nonempty names without slashes for assembly changes")
            child = path + "/" + key if path else key
            if key not in a or key not in b:
                output[child] = dict(reference=a.get(key), rebuilt=b.get(key),
                                     added=key in b, intended=key in b and child in intended
                                     and intended[child] == b[key])
            else:
                _changes(a[key], b[key], child, intended, output)
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            _changes(x, y, f"{path}/{i}", intended, output)
    else:
        output[path] = dict(reference=a, rebuilt=b, intended=False)


def audit(reference, rebuilt, tolerance_m, coverage_tolerance, solve_fields, intended, transfer=None):
    if not isinstance(intended, dict) or not all(isinstance(p, str) and p for p in intended):
        raise ValueError("give intended as changed paths mapped to new values")
    cases = dict(reference=reference, rebuilt=rebuilt)
    if reference["frame"] != rebuilt["frame"]:
        raise ValueError("register both assemblies in the same frame")
    frame = reference["frame"]
    changes = {}
    _changes(_settings(reference), _settings(rebuilt), "", intended, changes)
    unused = sorted(set(intended)-changes.keys())
    bindings = {}
    meshes = {}
    for side, case in cases.items():
        meshes[side] = {name: gmsh.read(frame=frame, **body["mesh"])
                        for name, body in case["bodies"].items()}
        for path, label in _bindings(case):
            if len(label) != 2 or not all(isinstance(s, str) for s in label):
                raise ValueError(f"give [body, patch] at {path}")
            bindings.setdefault(tuple(label), {}).setdefault(side, []).append(path)
    patches = []
    for (name, patch), uses in sorted(bindings.items()):
        row = dict(body=name, patch=patch, uses=uses, within=False)
        patches.append(row)
        if not all(name in mesh for mesh in meshes.values()):
            row["reason"] = "missing body"
            continue
        try:
            row.update(gmsh.compare_patch(meshes["reference"][name], meshes["rebuilt"][name],
                                          patch, tolerance_m=tolerance_m,
                                          coverage_tolerance=coverage_tolerance))
        except ValueError as error:
            row["reason"] = str(error)
    # A local-node array cannot in general follow a renumbered mesh.
    unmapped = []
    for name, value in ((rebuilt.get("thermal") or {}).get("initial_K") or {}).items():
        if isinstance(value, list) and name in meshes["reference"] and name in meshes["rebuilt"]:
            if meshes["reference"][name]["nodes_m"] != meshes["rebuilt"][name]["nodes_m"]:
                unmapped.append(name)
    from ._region_audit import audit as regions
    volumes = {name: regions({k: v[name] for k, v in meshes.items() if name in v},
                             cases, coverage_tolerance, name)
               for name in sorted(meshes["reference"].keys() | meshes["rebuilt"].keys())}
    geometry = all(r["within"] for body in volumes.values() for r in body.values())
    geometry = geometry and bool(patches) and all(row["within"] for row in patches)
    if transfer:
        unmapped = []
    within = geometry and not unmapped and not unused and all(c["intended"] for c in changes.values())
    result = dict(frame=frame, within=within, geometry_within=geometry, regions=volumes, patches=patches,
                  changes=changes, unused_intent=unused, unmapped_initial_K=unmapped,
                  tolerance_m=tolerance_m, coverage_tolerance=coverage_tolerance, solved=False)
    if within and transfer:
        from . import _remap
        _remap.transfer(cases, meshes, transfer, result, solve_fields, coverage_tolerance)
    elif within and solve_fields:
        result.update(fields={k: import_contact.solve(**v) for k, v in cases.items()}, solved=True)
    return result
