"""Compile tagged engineering meshes into an auditable partition_history."""
import argparse
import json

import numpy as np

from . import gmsh, mesh_project as mp
from .field_store import _box_index, _integrals


def _changes(old, new, expected, rtol):
    names = old.keys() | new.keys()
    if set(expected) != names:
        raise ValueError("declare retained_m3 for every previous and current physical region")
    result = {}
    for name in sorted(names):
        before = float(old[name][2].sum()) if name in old else 0.
        after = float(new[name][2].sum()) if name in new else 0.
        common = 0.
        row = result[name] = {}
        if before and after:
            src, left, dv = old[name]
            dst, right, weights = new[name]
            sent = np.zeros_like(dv)
            find = _box_index(left.min(axis=1), left.max(axis=1))
            _, got = _integrals(src, left, np.empty((len(src), 0)), "cells",
                                find, sent, dst, right)
            common = float(got.sum())
            for side, fraction in (("old", sent/dv), ("new", got/weights)):
                if not np.all(fraction <= 1+rtol):
                    raise ValueError(f"multiple coverage in {name}")
                row[side+"_max_uncovered_fraction"] = max(0., float(1-fraction.min()))
        row.update(retained_m3=common, removed_m3=max(0., before-common),
                   added_m3=max(0., after-common))
        if not (0 <= expected[name] <= min(before, after)*(1+rtol)
                and abs(common-expected[name]) <= rtol*(min(before, after) or max(before, after))):
            raise ValueError(f"unexpected retained volume for {name}: {row}")
    return result


def _loads(grid, anchors, fixed_axes, forces, heat, volumes):
    fixed = set()
    for patch, axes in fixed_axes.items():
        if not axes or any(type(i) is not int or i not in range(3) for i in axes):
            raise ValueError("use xyz support indices")
        fixed.update(3*j+i for j in anchors[patch]["nodes"] for i in axes)
    x = np.asarray(grid["nodes_m"])
    loads = np.zeros_like(x, dtype=float)
    for patch, value in forces.items():
        f = np.asarray(value, float)
        if f.shape != (3,) or not np.isfinite(f).all():
            raise ValueError("give finite total xyz force in N")
        tri = np.asarray(anchors[patch]["triangles"])
        a, b, c = x[tri].transpose(1, 0, 2)
        area = np.linalg.norm(np.cross(b-a, c-a), axis=1)
        np.add.at(loads, tri, area[:, None, None]*f/(3*area.sum()))
    power = np.zeros(len(grid["tetrahedra"]))
    for name, watts in heat.items():
        if name not in volumes or not np.isfinite(watts):
            raise ValueError("name a present heated region and finite total watts")
        dv = volumes[name][2]
        power[np.asarray(grid["cell_regions"]) == name] = watts*dv/dv.sum()
    return dict(fixed=sorted(fixed), loads_N=loads.tolist(), cell_power_W=power.tolist())


def _patch_check(original, grid, name, role, shift, change, tolerance, rtol):
    if set(change)-{"rotation", "footprint_m"}:
        raise ValueError("use rotation and/or footprint_m")
    R = np.asarray(change.get("rotation", np.eye(3)), float)
    if (R.shape != (3,3) or not np.allclose(R.T@R, np.eye(3), atol=1e-12, rtol=0)
            or not np.linalg.det(R) > 0):
        raise ValueError("use a proper rotation about the frame origin")
    target = dict(original, nodes_m=np.asarray(original["nodes_m"])@R.T+shift)
    options = dict(tolerance_m=tolerance, coverage_tolerance=rtol)
    check = gmsh.compare_patch(target, grid, name, **options)
    identity = check
    if "footprint_m" in change:
        # Independent outward triangles in final frame coordinates.
        tris = np.asarray(change["footprint_m"], float)
        if (tris.ndim != 3 or tris.shape[1:] != (3,3) or not len(tris)
                or not np.isfinite(tris).all()):
            raise ValueError("give finite outward footprint_m triangles")
        xyz, ids = np.unique(tris.reshape(-1,3), axis=0, return_inverse=True)
        expected = dict(frame=grid["frame"], nodes_m=xyz, faces={name:ids.reshape(-1,3)})
        identity = gmsh.compare_patch(expected, grid, name, **options)
        check["expected_coverage"] = identity
    if not identity["within"]:
        raise ValueError(f"changed {role} footprint at {name}")
    return check


def compile_history(*, source, frame, layers, assignments, materials, capacity_J_m3K,
                    conductivity_W_mK, reference_K, fixed_axes, force_N=None,
                    power_W=None, interfaces=(), initial_K=None, baths=None,
                    gauge_patches=(), drive_patches=(), tolerance_m=1e-10, coverage_rtol=1e-8):
    """Use reference_K as stress-free datum. Advance on the previous grid before each edit."""
    if (not mp._names([source, frame, *assignments, *materials]) or not layers
            or set(assignments.values()) != set(materials)
            or set(materials) != set(capacity_J_m3K) or set(materials) != set(conductivity_W_mK)
            or not 0 <= tolerance_m < np.inf or not 0 <= coverage_rtol < 1
            or not 0 < reference_K < np.inf or not fixed_axes):
        raise ValueError("check source, frame, material tables, datum, supports and tolerances")
    force_N, power_W = force_N or {}, power_W or {}
    roles = dict(support=set(fixed_axes), load=set(force_N) | set(drive_patches),
                 gauge=set(gauge_patches), bath=set(baths or {}))
    patches = set.union(*roles.values())
    edits, initial, seen = [], {}, set()
    for i, layer in enumerate(layers):
        t = layer["time_s"]
        if not (t == 0 if not i else edits[-1]["time_s"] < t < np.inf):
            raise ValueError("start at zero and increase time_s")
        grid, anchors = mp._resolve(**layer["layer"])
        volumes = dict(mp._volumes(grid))
        seen.update(volumes)
        if (grid["frame"] != frame or not volumes.keys() <= assignments.keys()
                or not patches <= anchors.keys() or layer["expected_regions"] is None):
            raise ValueError("check physical regions, load selections, frame and SI dimensions")
        audit = mp._audit_regions(grid, None, layer["expected_regions"], tolerance_m,
                                  coverage_rtol, False)
        if not i:
            original, owners = grid, anchors
        patch_audit, by_role = {}, {}
        offsets = layer.get("offsets_m", {})
        changes_by_role = layer.get("patch_changes", {})
        if not (offsets.keys() | changes_by_role.keys()) <= roles.keys():
            raise ValueError("unknown patch role")
        for role, names in roles.items():
            moves = offsets.get(role, {})
            specs = changes_by_role.get(role, {})
            if not (moves.keys() | specs.keys()) <= names or (not i and (moves or specs)):
                raise ValueError("declare patch changes from the first layer for active patches")
            for name in sorted(names):
                if anchors[name]["region"] != owners[name]["region"]:
                    raise ValueError(f"changed supporting region at {name}")
                shift = np.asarray(moves.get(name, [0.,0.,0.]), float)
                if shift.shape != (3,) or not np.isfinite(shift).all():
                    raise ValueError("give finite xyz offsets_m")
                if i:
                    patch_audit[name] = _patch_check(original, grid, name, role, shift,
                        specs.get(name, {}), tolerance_m, coverage_rtol)
                    by_role.setdefault(role, {})[name] = patch_audit[name]
        if not i and initial_K is not None and set(initial_K) != set(volumes):
            raise ValueError("give initial_K for every original region")
        changes = _changes(previous if i else volumes, volumes, layer["retained_m3"], coverage_rtol)
        mesh = dict(frame=frame, nodes_m=grid["nodes_m"], tetrahedra=grid["tetrahedra"],
                    cell_bodies=grid["cell_regions"], faces=grid["faces"],
                    cell_regions=[assignments[k] for k in grid["cell_regions"]])
        fill = {}
        for name, (cells, _, _) in volumes.items():
            material = assignments[name]
            fill[name] = {material: dict(temperature_K=reference_K, displacement_m=[0.]*3)}
            if not i:
                nodes = np.unique(cells).tolist()
                value = reference_K if initial_K is None else initial_K[name]
                temp = np.asarray(value, float)
                if not temp.ndim:
                    temp = np.full(len(nodes), temp)
                if temp.shape != (len(nodes),) or not np.all((temp > 0) & np.isfinite(temp)):
                    raise ValueError("give positive initial_K in sorted regional node order")
                initial[name] = {material: dict(nodes=nodes, temperature_K=temp.tolist(),
                                                displacement_m=[[0.]*3 for _ in nodes])}
        registration = dict(source=source, frame=frame, assignments=assignments,
                            length_m=grid["length_m"], regions=audit, changes=changes,
                            patches=patch_audit, fixed_axes=fixed_axes, force_N=force_N,
                            power_W=power_W, selections=layer["layer"]["selections"],
                            region_ids=layer["layer"]["regions"])
        if changes_by_role:
            registration.update(patch_changes=changes_by_role, coverage_by_role=by_role)
        if changes_by_role or offsets or baths or gauge_patches or drive_patches:
            registration.update(offsets_m=offsets, roles={k:sorted(v) for k,v in roles.items()},
                                baths=baths or {})
        edit = dict(time_s=t, rebuilt=mesh, fill=fill, registration=registration)
        if i:
            edit["advance"] = advance
        elif initial_K is not None:
            edit["identity"] = True
        edits.append(edit)
        advance = dict(source=source, material=materials, conductivity_W_mK=conductivity_W_mK,
                       interfaces=layer.get("interfaces", interfaces),
                       substeps=layer.get("substeps", 1),
                       **_loads(grid, anchors, fixed_axes, force_N, power_W, volumes))
        if baths:
            from ._partition_step import bath_terms
            bath_terms(mesh, baths, None, len(mesh["nodes_m"]))
            advance["baths"] = baths
        previous = volumes
    if seen != set(assignments):
        raise ValueError("unused physical region")
    return dict(reference=edits[0]["rebuilt"], fields=initial, reference_K=reference_K,
                capacity_J_m3K=capacity_J_m3K, coverage_rtol=coverage_rtol, edits=edits)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=argparse.FileType("r", encoding="utf-8"))
    print(json.dumps(compile_history(**json.load(parser.parse_args().job)), allow_nan=False))
