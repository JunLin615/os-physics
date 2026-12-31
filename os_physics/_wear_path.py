"""Fixed recession, renewed P1 traces and changing loads on a timed stack."""
from copy import deepcopy
from itertools import combinations

import numpy as np

from . import import_contact, layer_contact


def _split(case, bindings, old_u):
    """Insert one centroid on each seat triangle without cutting shared edges."""
    mesh, heat, meta = case["structure"], case["thermal"], case["metadata"]
    faces = {tuple(key): triangles for key, triangles in bindings["faces"]}
    ranges = meta.pop("layer_nodes")
    layers = {k:list(range(*ranges[k])) for k in sorted(ranges,key=ranges.get)}
    meta["layer_node_ids"] = layers
    names = list(layers)
    children = {}
    displacement = list(old_u)
    for patch, lower, upper in zip(case["patches"], names[:-1], names[1:], strict=True):
        for side, key in (("faces",(upper,"z-")), ("other",(lower,"z+"))):
            triangles = []
            for tri in faces[key]:
                node = len(mesh["nodes_m"])
                xyz = np.array([mesh["nodes_m"][i] for i in tri])
                # Preserve a constant z exactly at the separating plane.
                point = xyz.mean(axis=0)
                point[2] = np.clip(point[2], xyz[:,2].min(), xyz[:,2].max())
                mesh["nodes_m"].append(point.tolist())
                layers[key[0]].append(node)
                displacement.append(np.mean([old_u[i] for i in tri],axis=0).tolist())
                heat["initial_K"].append(sum(heat["initial_K"][i] for i in tri)/3)
                heat["nodal_power_W"].append(0.)
                children[tuple(sorted(tri))] = node
                triangles.extend(tri[:i]+[node]+tri[i+1:] for i in range(3))
            faces[key] = patch[side] = triangles

    cells, materials = [], []
    for tet, material in zip(mesh["tetrahedra"], mesh["material_ids"], strict=True):
        # A layer tetrahedron has at most one horizontal boundary face.
        for tri in combinations(tet,3):
            node = children.pop(tuple(sorted(tri)), None)
            if node is not None:
                cells.extend([node if i == j else i for i in tet] for j in tri)
                materials.extend([material]*3)
                break
        else:
            cells.append(tet)
            materials.append(material)
    if children:
        raise ValueError("unbound wear facets")
    mesh.update(tetrahedra=cells, material_ids=materials)
    restraints = {}
    case["foundations"] = []
    for fixture in bindings["fixtures"]:
        key = tuple(fixture["face"])
        ids = np.unique(faces[key]).tolist()
        if "fixed_axes" in fixture:
            restraints[key] = [3*i+d for i in ids for d in fixture["fixed_axes"]]
        if "fixed_K" in fixture:
            for i in ids:
                heat["fixed_K"][str(i)] = fixture["fixed_K"]
                heat["initial_K"][i] = fixture["fixed_K"]
        if "stiffness_N_m3" in fixture:
            case["foundations"].append(dict(faces=faces[key],
                stiffness_N_m3=fixture["stiffness_N_m3"]))
    mesh["fixed"] = sorted({i for dofs in restraints.values() for i in dofs})
    xyz = np.array(mesh["nodes_m"])[cells]
    volume = abs(np.linalg.det(xyz[:,1:]-xyz[:,:1]))/6
    cv = np.asarray(heat["capacity_J_m3K"])[materials]
    rise = np.asarray(heat["initial_K"])-heat["reference_K"]
    energy = float((volume*cv) @ rise[cells].mean(axis=1))
    meta["restart_adjustment_J"] = energy-sum(r["projected_J"] for r in meta["wear_transfer"].values())
    return faces, restraints, displacement


def resume(stage, times, stages, travel, rate, tolerance):
    bindings = stage.get("wear_bindings")
    if bindings is None:
        raise ValueError("rerun with wear_m3_J to record named wear bindings")
    clock = np.asarray(times,float)
    if (not stages or clock.shape != (len(stages)+1,) or clock[0] != 0
            or not np.isfinite(clock).all() or np.any(np.diff(clock)<=0)):
        raise ValueError("give increasing times_s from zero with one interval per stage")
    if rate is not None and (type(rate) not in (int,float) or not 0 <= rate < np.inf):
        raise ValueError("give nonnegative finite reentry_rate_per_s")
    if travel is None:
        travel = [{} for _ in stages]
    if len(travel) != len(stages):
        raise ValueError("give one travel_m map per stage")
    if stage["case"]["thermal"].get("capacity_law") is not None:
        raise ValueError("worn_path requires constant heat capacities")
    template = layer_contact.worn_case(stage,float(clock[1]),coverage_rtol=tolerance)
    if template["thermal"].get("cavities") or template["thermal"].get("baths"):
        raise ValueError("worn_path requires fixture baths without cavities or Robin faces")
    previous = deepcopy(stage["result"])
    row = previous["history"][0]
    faces, restraints, row["structure"]["displacement_m"] = _split(
        template, bindings, row["structure"]["displacement_m"])
    layers = template["metadata"]["layer_node_ids"]
    names = list(layers)
    history = [dict(result=previous, summary=[dict(time_s=0., travel_m={})])]
    for i,(loads, shifts) in enumerate(zip(stages,travel)):
        if not isinstance(shifts,dict) or set(shifts)-set(names):
            raise ValueError("key travel_m by layer name")
        case = deepcopy(template)
        xyz = np.asarray(case["structure"]["nodes_m"])
        footprints = deepcopy(bindings["footprints"])
        for name, ids in layers.items():
            delta = np.asarray(shifts.get(name,[0.,0.]),float)
            if delta.shape != (2,) or not np.isfinite(delta).all():
                raise ValueError("give finite xy travel_m")
            xyz[ids,:2] += delta
            spec = footprints[name]
            spec["origin_m"] = (delta+spec["origin_m"]).tolist()
        case["structure"]["nodes_m"] = xyz.tolist()
        case["steps"] = [import_contact._step(xyz, restraints, faces, **loads)]
        case["thermal"]["times_s"] = [0.,float(clock[i+1]-clock[i])]
        if i:
            case["thermal"]["initial_K"] = history[-1]["result"]["history"][0]["temperature_K"]
        overlaps = []
        for patch,a,b in zip(case["patches"],names,names[1:]):
            patch["overlap_m2"] = layer_contact._common(footprints[a],footprints[b],True)
            overlaps.append(patch["overlap_m2"])
        time = float(clock[i+1])
        memory = None if rate is None else (history,rate,time)
        report, jump = layer_contact._carry(case,names,shifts,history[-1],None,True,
                                            None,False,None,memory)
        step = layer_contact._solve(case)
        layer_contact._local_work(step,jump,history[-1] if i else None)
        step["summary"][0].update(time_s=time, travel_m=shifts, overlap_m2=overlaps,
                                   friction_history=report)
        history.append(step)
    return dict(stages=history[1:],summary=[s["summary"][0] for s in history[1:]])
