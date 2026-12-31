"""Run named SI loads on one or more independently tagged tetrahedral meshes."""
from copy import deepcopy
from itertools import combinations

import numpy as np

from . import gmsh, parts, solve as run


def _names(values):
    return all(isinstance(v, str) and v.strip() for v in values)


def _native(nodes_m, tetrahedra, cell_regions, faces, frame, expected=None):
    x = np.asarray(nodes_m)
    if (x.ndim != 2 or x.shape[1] != 3 or x.dtype.kind not in "iuf"
            or not np.isfinite(x).all()):
        raise ValueError("provide finite xyz nodes_m")

    def check(rows, size):
        if not rows or any(len(row) != size or len(set(row)) != size or
                           any(type(i) is not int or not 0 <= i < len(x) for i in row)
                           for row in rows):
            raise ValueError("invalid zero-based connectivity")

    check(tetrahedra, 4)
    if len(cell_regions) != len(tetrahedra) or len(np.unique(tetrahedra)) != len(x):
        raise ValueError("label every tetrahedron and use every node")
    for group in faces.values():
        check(group, 3)
    return gmsh._registered(x.astype(float), tetrahedra, cell_regions, deepcopy(faces),
                            frame, 1., None, expected, list(range(len(x))),
                            list(range(len(tetrahedra))))


def _volumes(grid):
    x = np.asarray(grid["nodes_m"])
    labels = np.asarray(grid["cell_regions"])
    connectivity = np.asarray(grid["tetrahedra"])
    for name in sorted(set(labels.tolist())):
        cells = connectivity[labels == name]
        points = x[cells]
        dv = np.linalg.det(points[:, 1:] - points[:, :1])/6
        yield name, (cells, points, dv)


def _audit_regions(grid, reference, expected, tolerance_m, coverage_tolerance, check_volume):
    from .field_store import _box_index, _integrals

    audit = {}
    if expected is not None and set(expected) != set(grid["cell_regions"]):
        raise ValueError("give independent dimensions for every region")
    for name, (cells, points, dv) in _volumes(grid):
        volume = float(dv.sum())
        center = np.average(points.mean(axis=1), axis=0, weights=dv)
        row = audit[name] = dict(volume_m3=volume, centroid_m=center.tolist())
        if expected is not None:
            spec = expected[name]
            target = np.asarray(spec["centroid_m"], float)
            v = spec["volume_m3"]
            if (target.shape != (3,) or not 0 < v < np.inf
                    or not abs(volume/v-1) <= coverage_tolerance
                    or not np.linalg.norm(center-target) <= tolerance_m):
                raise ValueError(f"check region {name} scale and placement: {row}")
        if reference is not None and check_volume:
            src, left, weights = reference[name]
            find = _box_index(left.min(axis=1), left.max(axis=1))
            sent = np.zeros_like(weights)
            _, received = _integrals(src, left, np.empty((len(src), 0)), "cells",
                                     find, sent, cells, points)
            row.update(common_m3=float(received.sum()),
                       reference_error=float(np.max(abs(sent/weights-1))),
                       layer_error=float(np.max(abs(received/dv-1))))
            if not (row["reference_error"] <= coverage_tolerance and
                    row["layer_error"] <= coverage_tolerance):
                raise ValueError(f"changed volume coverage at {name}: {row}")
    return audit


def _resolve(mesh, regions, selections, merge_faces=False):
    if "text" in mesh:
        if type(mesh.get("length_m")) not in (int, float):
            raise ValueError("specify metres per MSH unit as length_m")
        grid = gmsh.read(**mesh)
    else:
        grid = _native(**mesh)
    if type(merge_faces) is not bool:
        raise ValueError("merge_faces must be boolean")
    for labels, names, merge in ((regions, grid["cell_regions"], False),
                                 (selections, grid["faces"], merge_faces)):
        if (not labels or set(labels) != set(names) or not _names(labels)
                or not _names(labels.values())
                or (not merge and len(set(labels.values())) != len(labels))):
            raise ValueError("map all local regions and selections to distinct physical IDs")
    grid["cell_regions"] = [regions[k] for k in grid["cell_regions"]]
    groups = {}
    for local, triangles in grid["faces"].items():
        groups.setdefault(selections[local], []).extend(triangles)
    grid.update(faces=groups, patches=gmsh._patches(np.asarray(grid["nodes_m"]), groups),
                node_sets={k: np.unique(v).tolist() for k, v in groups.items()})
    owners = {tuple(sorted(face)): region for cell, region in
              zip(grid["tetrahedra"], grid["cell_regions"]) for face in combinations(cell, 3)}
    anchors = {}
    for name, faces in grid["faces"].items():
        adjacent = {owners[tuple(sorted(face))] for face in faces}
        if len(adjacent) != 1:
            raise ValueError(f"split {name} by adjacent physical region")
        anchors[name] = dict(nodes=grid["node_sets"][name], triangles=faces,
                             region=adjacent.pop(), **grid["patches"][name])
    return grid, anchors


def _structure(grid, anchors, materials, assignments, fixed_axes, traction_Pa,
               pressure_Pa, gravity_m_s2, order):
    fixed, edges, loads = set(), set(), []
    for name, axes in fixed_axes.items():
        if not axes or any(type(j) is not int or j not in range(3) for j in axes):
            raise ValueError(f"specify xyz axis indices for {name}")
        fixed.update(3*i+j for i in anchors[name]["nodes"] for j in axes)
        edges.update((a, b, j) for tri in anchors[name]["triangles"]
                     for a, b in combinations(sorted(tri), 2) for j in axes)
    x = np.asarray(grid["nodes_m"])
    for name, law in traction_Pa.items():
        loads.extend(parts._tractions(np.asarray(anchors[name]["triangles"]), x, law))
    for name, p in pressure_Pa.items():
        loads.extend([tri, dict(pressure_Pa=p)] for tri in anchors[name]["triangles"])
    ids = {k: i for i, k in enumerate(materials)}
    case = dict(frame=grid["frame"], nodes_m=grid["nodes_m"], tetrahedra=grid["tetrahedra"],
                materials=list(materials.values()), gravity_m_s2=gravity_m_s2, order=order,
                material_ids=[ids[assignments[k]] for k in grid["cell_regions"]],
                fixed=sorted(fixed), tractions=loads)
    if order == 2:
        case["midpoint_axes"] = [list(edge) for edge in sorted(edges)]
    return case


def solve(source, frame, layers, materials, assignments, fixed_axes, *,
          thermal=None, traction_Pa=None, pressure_Pa=None, gravity_m_s2=(0, 0, 0),
          order=1, expected_regions=None, check_volume=False, tolerance_m=1e-10, coverage_tolerance=1e-10):
    """Check all selection identities before solving any mesh in the project."""
    if (not layers or not materials or not _names([source, frame, *layers, *materials])
            or set(assignments.values()) != set(materials)):
        raise ValueError("name source, frame, layers and assign every material")
    if not 0 <= tolerance_m < np.inf or not 0 <= coverage_tolerance < 1:
        raise ValueError("specify distance and fractional coverage tolerances")
    if type(check_volume) is not bool:
        raise ValueError("check_volume must be boolean")
    reference = volumes = None
    output = {}
    for key, layer in layers.items():
        try:
            grid, anchors = _resolve(**layer)
            if grid["frame"] != frame or set(grid["cell_regions"]) != set(assignments):
                raise ValueError("frame or physical regions differ from project")
            regions = _audit_regions(grid, volumes, expected_regions, tolerance_m,
                                     coverage_tolerance, check_volume)
            audit = {}
            if reference is None:
                reference, original = grid, anchors
                if check_volume:
                    volumes = dict(_volumes(grid))
            else:
                if anchors.keys() != original.keys():
                    raise ValueError("physical selection IDs differ")
                for name, anchor in anchors.items():
                    if anchor["region"] != original[name]["region"]:
                        raise ValueError(f"adjacent region changed at {name}")
                    audit[name] = gmsh.compare_patch(reference, grid, name,
                        tolerance_m=tolerance_m, coverage_tolerance=coverage_tolerance)
                    if not audit[name]["within"]:
                        raise ValueError(f"changed footprint at {name}")
            structure = _structure(grid, anchors, materials, assignments, fixed_axes,
                                   traction_Pa or {}, pressure_Pa or {}, gravity_m_s2, order)
            meta = dict(source=source, layer=key, assignments=assignments,
                        material_names=list(materials), cell_regions=grid["cell_regions"],
                        node_tags=grid["node_tags"], cell_tags=grid["cell_tags"],
                        regions=layer["regions"], selections=layer["selections"],
                        length_m=grid["length_m"], placement=grid["placement"])
            case = (dict(kind="solid", metadata=meta, **structure) if thermal is None else
                    dict(kind="assembly", metadata=meta,
                         **parts._thermal(structure, materials, anchors, tolerance_m, **thermal)))
            output[key] = dict(case=case, selections=anchors, audit=audit, region_audit=regions)
        except (KeyError, ValueError, TypeError) as exc:
            raise ValueError(f"layer {key}: {exc}") from exc
    for key, row in output.items():
        try:
            row["fields"] = run(row["case"])
        except (KeyError, ValueError, TypeError, RuntimeError) as exc:
            raise ValueError(f"layer {key}: {exc}") from exc
    return dict(source=source, frame=frame, reference=next(iter(layers)), layers=output)
