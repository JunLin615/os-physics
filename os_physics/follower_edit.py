"""Bodywise cut, fill and replacement in the fixed material frame of a follower."""
import numpy as np

from . import cad_shared, follower_contact, follower_solid, gmsh
from ._remap import _cells
from .overlap import _array


def _skin(mesh, spec, pose, u, t):
    ids = np.array([tri for name in spec["skin"] for tri in mesh["faces"][name]])
    x = np.array(mesh["nodes_m"])
    current = (x+u) @ np.array(pose["rotation"]).T + pose["translation_m"]
    return follower_contact._skin(ids, current, t), follower_contact._skin(ids, x, t)


def _read(geometry, specs, materials):
    if not specs or specs.keys() != geometry["bodies"].keys() or specs.keys() != materials.keys():
        raise ValueError("match body, mesh and material names")
    meshes = {}
    for name, spec in specs.items():
        data = gmsh.read(**geometry["bodies"][name]["mesh"])
        if data["frame"] != geometry["frame"]:
            raise ValueError("inconsistent frame")
        material = materials[name]
        if not isinstance(material, str) or not material.strip():
            raise ValueError("supply material names")
        labels = set(spec["skin"]) | set(spec["fixed_axes"])
        if not spec["skin"] or labels-data["faces"].keys():
            raise ValueError("check skin and restraint faces")
        n = len(data["tetrahedra"])
        meshes[name] = dict(data, regions={name:material}, cell_regions=[material]*n,
                            cell_bodies=[name]*n, step_sha256=geometry.get("step_sha256"))
    return meshes


def prepare(geometry, rebuilt, specs, state, *, bodies, pairs, old_material, new_material,
            added_K, added_displacement_m, reference_K, added_poses=None, renew_skin=(),
            preserve_unchanged=False):
    a, b = _read(geometry, specs, old_material), _read(rebuilt, bodies, new_material)
    if (not pairs or set(added_K) != set(b) or set(added_displacement_m) != set(b)
            or set(added_poses or {}) != b.keys()-a.keys()
            or not 0 < reference_K < np.inf or any(not 0 < v < np.inf for v in added_K.values())):
        raise ValueError("check pairs, datum, fill fields and new body poses")
    keep = {k for k in a.keys() & b.keys() if old_material[k] == new_material[k]}
    if set(renew_skin)-keep:
        raise ValueError("renew only retained body skins")
    keep.difference_update(renew_skin)
    properties = {}
    for group, labels in ((specs,old_material),(bodies,new_material)):
        for k, spec in group.items():
            record = [spec[f] for f in ("material","capacity_J_m3K","conductivity_W_mK","reference_K")]
            if properties.setdefault(labels[k],record) != record:
                raise ValueError("change material ID when properties change")
    capacities = {k:v[1] for k,v in properties.items()}
    n = sum(len(mesh["nodes_m"]) for mesh in a.values())
    T = _array(state["temperature_K"],(n,), "temperature")
    U = _array(state["displacement_m"],(n,3), "displacement")
    old, original, new, revised, reports, output, poses = {}, {}, {}, {}, {}, {}, {}
    offset = 0
    t, u = [], []
    for k in sorted(a.keys() | b.keys()):
        if k in a:
            ids = slice(offset, offset+len(a[k]["nodes_m"]))
            offset = ids.stop
            pose = state["poses"][k]
            old[k], original[k] = _skin(a[k],specs[k],pose,U[ids],T[ids])
        else:
            pose = follower_solid._pose(added_poses[k])
        if k in a and k in b:
            row = cad_shared.reshape(a[k], b[k], temperature_K=T[ids], displacement_m=U[ids],
                reference_K=reference_K, capacity_J_m3K=capacities, added_K={k:added_K[k]},
                added_displacement_m={k:added_displacement_m[k]})
            if preserve_unchanged and k in keep and a[k] == b[k]:
                row.update(initial_K=T[ids].tolist(), displacement_m=U[ids].tolist(),
                           initial_delta_K=(T[ids]-reference_K).tolist(),
                           after_J=row["before_J"], retained_J=row["before_J"],
                           added_J=0., removed_J=0., added_m3=0., removed_m3=0.,
                           retained_m3=row["source_m3"], projected_J=row["before_J"],
                           assembly_change_J=0., imbalance_J=0., identity=True)
                row["target"]["after_J"] = row["source"]["before_J"]
                row["target"]["retained_J"] = row["source"]["before_J"]
                row["target"]["retained_m3"] = row["source"]["source_m3"]
                for table, key in (("source","removed"),("target","added")):
                    for unit in ("_J","_m3"):
                        row[table][key+unit] = [0.]*len(a[k]["tetrahedra"])
                row["bodies"][k] = {name:row[name] for name in row["bodies"][k]}
        elif k in a:
            cells, _, volumes = _cells(a[k])
            energy = float(capacities[old_material[k]]*(volumes @ (T[ids][cells]-reference_K).mean(1)))
            row = dict(before_J=energy, removed_J=energy, retained_J=0., added_J=0., after_J=0.,
                       removed_m3=float(volumes.sum()), added_m3=0., retained_m3=0., imbalance_J=0.)
        else:
            volume = float(_cells(b[k])[2].sum())
            energy = capacities[new_material[k]]*volume*(added_K[k]-reference_K)
            fill = _array(added_displacement_m[k], (3,), "fill")
            count = len(b[k]["nodes_m"])
            row = dict(before_J=0., removed_J=0., retained_J=0., added_J=energy, after_J=energy,
                       removed_m3=0., added_m3=volume, retained_m3=0., imbalance_J=0.,
                       initial_K=[added_K[k]]*count, displacement_m=[fill.tolist() for _ in range(count)])
        row.update(old_material=old_material.get(k), new_material=new_material.get(k),
                   reference_K=reference_K)
        reports[k] = row
        if k not in b:
            continue
        poses[k] = pose
        spec = bodies[k]
        mapped = np.array(row["displacement_m"])
        for key, axes in spec["fixed_axes"].items():
            mapped[np.ix_(b[k]["node_sets"][key],axes)] = 0.
        row["restraint_max_change_m"] = float(abs(mapped-row["displacement_m"]).max())
        row["displacement_m"] = mapped.tolist()
        new[k], revised[k] = _skin(b[k],spec,pose,mapped,row["initial_K"])
        output[k] = dict(spec, initial_K=row["initial_K"])
        t.extend(row["initial_K"])
        u.extend(mapped.tolist())
    return old, original, new, revised, reports, output, poses, t, u, keep
