"""Thermal restart after material removal and addition in a fixed frame."""
import argparse
import json

import numpy as np

from ._remap import _cells
from .field_store import _box_index
from .rebuild_p1 import _geometry
from .voxel import _integrate


def _prepare(mesh, capacities):
    _geometry(mesh, capacities)
    labels = mesh["cell_bodies"]
    materials = mesh["cell_regions"]
    if (set(labels) != set(mesh["regions"])
            or [mesh["regions"][k] for k in labels] != list(materials)):
        raise ValueError("check body assignments and material names")
    cells, points, size = _cells(mesh)
    c = np.asarray([capacities[k] for k in materials], float)
    if (not np.isfinite(c).all() or c.min() <= 0 or c.shape != size.shape
            or not np.isfinite(size).all() or size.min() <= 0):
        raise ValueError("require positive volumes and volumetric capacities")
    return cells, points, size, c


def _weights(left, right):
    span = np.ptp(right, axis=0)
    center = right.min(axis=0) + .5*span

    def planes(points):
        return np.linalg.inv(np.column_stack(((points-center)/span, np.ones(4)))).T

    a, b = planes(left), planes(right)
    try:
        v, _, gram = _integrate([a, b], quadratic=True)
    except ValueError as exc:
        if "unresolved voxel intersection" not in str(exc):
            raise
        # Retry a degenerate Cartesian clipping chart in target barycentric
        # coordinates. The canonical target simplex still lies in the unit cube.
        basis = (right[1:]-right[0]).T
        origin = right[0]+basis @ np.full(3,.5)
        local = np.linalg.solve(basis,(left-origin).T).T
        a = np.linalg.inv(np.column_stack((local,np.ones(4)))).T
        b = np.linalg.inv(np.column_stack((np.vstack([np.zeros(3),np.eye(3)])-.5,np.ones(4)))).T
        v, _, gram = _integrate([a,b], quadratic=True)
        if not v:
            return None
        return abs(np.linalg.det(basis))*(b @ gram @ a.T)
    if not v:
        return None
    # Rows are target P1 basis functions, columns source basis functions.
    return np.prod(span)*(b @ gram @ a.T)


def reshape(reference, rebuilt, *, temperature_K, capacity_J_m3K, reference_K,
            added_K, coverage_rtol=1e-8, displacement_m=None, added_displacement_m=None, replace_cells=None):
    """Keep same-body, same-material intersections and supply explicit fill temperatures."""
    frame = reference["frame"]
    if (not isinstance(frame, str) or not frame.strip() or frame != rebuilt["frame"]
            or not 0 < reference_K < np.inf or not 0 <= coverage_rtol < 1):
        raise ValueError("check shared frame, positive reference_K and coverage_rtol in [0,1)")
    if set(added_K) != set(rebuilt["regions"]) or any(
            not 0 < x < np.inf for x in added_K.values()):
        raise ValueError("give positive added_K for every rebuilt body")
    src, left, old_v, old_c = _prepare(reference, capacity_J_m3K)
    dst, right, new_v, new_c = _prepare(rebuilt, capacity_J_m3K)
    # Omit donor integrals on explicitly renewed receiver tetrahedra.
    # The normal remainder then removes the old stock and projects fill.
    if replace_cells is None:
        replace_cells = []
    if (not isinstance(replace_cells,list)
            or any(type(i) is not int or not 0 <= i < len(dst) for i in replace_cells)
            or len(set(replace_cells)) != len(replace_cells)):
        raise ValueError("use distinct rebuilt tetrahedron indices for replace_cells")
    replaced = set(replace_cells)
    old, new = reference["cell_bodies"], rebuilt["cell_bodies"]
    t = np.asarray(temperature_K, float)
    if t.shape != (len(reference["nodes_m"]),) or not np.isfinite(t).all() or t.min() <= 0:
        raise ValueError("supply positive source nodal temperature_K")
    dT = t[src]-reference_K
    candidates = _box_index(left.min(axis=1), left.max(axis=1))
    used = np.zeros(src.shape)
    received = np.zeros(dst.shape)
    heat = np.zeros(dst.shape)
    if (displacement_m is None) != (added_displacement_m is None):
        raise ValueError("give both source and fill displacements")
    if displacement_m is not None:
        from .overlap import _array
        u = _array(displacement_m, (len(t), 3), "displacement_m")
        if set(added_displacement_m) != set(new):
            raise ValueError("give displacement for each rebuilt body")
        fill_u = _array([added_displacement_m[k] for k in new], (len(new), 3), "fill")
        rhs = np.zeros((*dst.shape, 3))
    for j, tet in enumerate(right):
        if j in replaced:
            continue
        key = new[j]
        if reference["regions"].get(key) != rebuilt["regions"][key]:
            continue
        for i in candidates(tet.min(axis=0), tet.max(axis=0)):
            if old[i] != key:
                continue
            weights = _weights(left[i], tet)
            if weights is None:
                continue
            if displacement_m is not None:
                rhs[j] += weights @ u[src[i]]
            used[i] += weights.sum(axis=0)
            received[j] += weights.sum(axis=1)
            heat[j] += old_c[i]*(weights @ dT[i])

    def remainder(volume, mapped):
        full = volume[:, None]/4
        if not np.all((mapped >= -coverage_rtol*full) & (mapped <= (1+coverage_rtol)*full)):
            raise ValueError("inconsistent intersection weights, inspect both meshes")
        return np.maximum(full-mapped, 0.)

    cut = remainder(old_v, used)
    fill = remainder(new_v, received)
    before = old_c*old_v*dT.mean(axis=1)
    removed = old_c*(cut*dT).sum(axis=1)
    incoming = new_c[:, None]*fill*(np.array([added_K[k] for k in new])-reference_K)[:, None]
    capacity = np.bincount(dst.ravel(), np.repeat(new_v*new_c/4, 4))
    delta = np.bincount(dst.ravel(), (heat+incoming).ravel())/capacity
    initial = reference_K + delta
    if not np.isfinite(initial).all() or initial.min() <= 0:
        raise ValueError("invalid projected temperatures")
    after = new_c*new_v*(initial[dst]-reference_K).mean(axis=1)
    source = dict(before_J=before, removed_J=removed, removed_m3=cut.sum(axis=1), source_m3=old_v)
    target = dict(retained_J=heat.sum(axis=1), added_J=incoming.sum(axis=1),
                  added_m3=fill.sum(axis=1), target_m3=new_v,
                  retained_m3=received.sum(axis=1), after_J=after)

    def summary(a, b):
        row = {k:float(v[a].sum()) for k,v in source.items()}
        row.update({k:float(v[b].sum()) for k,v in target.items()})
        row["assembly_change_J"] = row["after_J"]-row["retained_J"]-row["added_J"]
        row["imbalance_J"] = row["after_J"]-row["before_J"]+row["removed_J"]-row["added_J"]
        return row

    total = summary(slice(None), slice(None))
    scale = (old_c @ old_v + new_c @ new_v)*max(reference_K, t.max(), max(added_K.values()))
    if not abs(total["imbalance_J"]) <= max(coverage_rtol, 1e-12)*scale:
        raise ValueError("thermal edit failed energy check")
    bodies = {k:summary(np.asarray(old)==k, np.asarray(new)==k)
              for k in sorted(set(old) | set(new))}
    fields = {}
    if displacement_m is not None:
        # Consistent P1 mass reproduces affine fields on a complete overlap.
        from . import _sparse
        rhs += fill[:, :, None]*fill_u[:, None, :]
        load = np.zeros((len(initial), 3))
        np.add.at(load, dst, rhs)
        mass = _sparse.matrix(dst, new_v[:, None, None]*(1+np.eye(4))/20, len(initial))
        solve = _sparse.factor(mass, "singular displacement projection")
        fields["displacement_m"] = np.column_stack([solve(b) for b in load.T]).tolist()
    return dict(**fields, frame=frame, reference_K=reference_K, added_K=added_K,
                step_sha256=[m["step_sha256"] for m in (reference, rebuilt)],
                initial_K=initial.tolist(), initial_delta_K=delta.tolist(),
                projected_J=float(capacity @ delta), bodies=bodies,
                source={k:v.tolist() for k,v in source.items()},
                target={k:v.tolist() for k,v in target.items()}, **total)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=argparse.FileType("r", encoding="utf-8"))
    print(json.dumps(reshape(**json.load(parser.parse_args().job)), allow_nan=False))
