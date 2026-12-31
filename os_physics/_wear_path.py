"""Fixed recession, renewed P1 traces and changing loads on a timed stack."""
from copy import deepcopy
from itertools import combinations

import numpy as np

from . import import_contact, layer_contact


def _bisect(simplex, midpoints):
    """Use identical edge order in each incident cell and boundary triangle."""
    pieces = [simplex]
    for edge in combinations(sorted(simplex), 2):
        if edge not in midpoints:
            continue
        a, b = edge
        children = []
        for part in pieces:
            if a in part and b in part:
                children.extend([midpoints[edge] if k == i else k for k in part] for i in edge)
            else:
                children.append(part)
        pieces = children
    return pieces


def _split(case, bindings, old_u, refine_edges):
    """Refine the two traces and all incident cells conformingly."""
    mesh, heat, meta = case["structure"], case["thermal"], case["metadata"]
    faces = {tuple(key): triangles for key, triangles in bindings["faces"]}
    ranges = meta.pop("layer_nodes")
    layers = {k:list(range(*ranges[k])) for k in sorted(ranges,key=ranges.get)}
    meta["layer_node_ids"] = layers
    names = list(layers)
    children, midpoints = {}, {}
    displacement = list(old_u)
    for patch, lower, upper in zip(case["patches"], names[:-1], names[1:], strict=True):
        for side, key in (("faces",(upper,"z-")), ("other",(lower,"z+"))):
            triangles = []
            for tri in faces[key]:
                if refine_edges:
                    for edge in combinations(sorted(tri), 2):
                        if edge in midpoints:
                            continue
                        node = len(mesh["nodes_m"])
                        midpoints[edge] = node
                        layers[key[0]].append(node)
                        mesh["nodes_m"].append(np.mean([mesh["nodes_m"][i] for i in edge],axis=0).tolist())
                        displacement.append(np.mean([old_u[i] for i in edge],axis=0).tolist())
                        heat["initial_K"].append(sum(heat["initial_K"][i] for i in edge)/2)
                        heat["nodal_power_W"].append(0.)
                    triangles.extend(_bisect(tri, midpoints))
                    continue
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

    if refine_edges:
        for key, triangles in faces.items():
            if key[1] not in ("z-", "z+"):
                faces[key] = [piece for tri in triangles for piece in _bisect(tri, midpoints)]
    cells, materials = [], []
    for tet, material in zip(mesh["tetrahedra"], mesh["material_ids"], strict=True):
        if refine_edges:
            split = _bisect(tet, midpoints)
            cells.extend(split)
            materials.extend([material]*len(split))
            continue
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
    return _fixtures(case, bindings, faces, displacement)


def _fixtures(case, bindings, faces, displacement):
    mesh, heat, meta = case["structure"], case["thermal"], case["metadata"]
    cells, materials = mesh["tetrahedra"], mesh["material_ids"]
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


def _replace(case, bindings, old_u, replacements, tolerance):
    from . import rebuild_p1

    mesh, heat, meta = case["structure"], case["thermal"], case["metadata"]
    ranges = meta.pop("layer_nodes")
    names = sorted(ranges,key=ranges.get)
    if not isinstance(replacements,dict) or not replacements or set(replacements)-set(names):
        raise ValueError("give replacement meshes keyed by layer")
    if any(heat["nodal_power_W"]):
        raise ValueError("replace nodal power with named stage heaters before remeshing")
    labels = meta["material_names"]
    cv = dict(zip(labels,heat["capacity_J_m3K"],strict=True))
    xyz, cells, materials, temp, disp = [], [], [], [], []
    faces, layers, audit = {}, {}, {}
    original = np.asarray(mesh["tetrahedra"])
    for name in names:
        a,b = ranges[name]
        mask = (original[:,0]>=a) & (original[:,0]<b)
        groups = {"/".join(map(str,key[1:])):(tuple(key),tri)
                  for key,tri in bindings["faces"] if key[0]==name}
        old = dict(frame=mesh["frame"], nodes_m=mesh["nodes_m"][a:b],
                   tetrahedra=(original[mask]-a).tolist(),
                   cell_regions=[labels[i] for i in np.asarray(mesh["material_ids"])[mask]],
                   faces={k:(np.asarray(tri)-a).tolist() for k,(_,tri) in groups.items()})
        new = replacements.get(name,old)
        if name in replacements:
            row = rebuild_p1.solve(reference=old,rebuilt=new,temperature_K=heat["initial_K"][a:b],
                                   displacement_m=old_u[a:b],capacity_J_m3K=cv,
                                   reference_K=heat["reference_K"],coverage_rtol=tolerance)
            audit[name] = row
            temp.extend(row["initial_K"])
            disp.extend(row["displacement_m"])
        else:
            temp.extend(heat["initial_K"][a:b])
            disp.extend(old_u[a:b])
        start = len(xyz)
        xyz.extend(np.asarray(new["nodes_m"],float).tolist())
        layers[name] = list(range(start,len(xyz)))
        cells.extend((np.asarray(new["tetrahedra"],int)+start).tolist())
        materials.extend(labels.index(v) for v in new["cell_regions"])
        for label,tri in new["faces"].items():
            faces[groups[label][0]] = (np.asarray(tri,int)+start).tolist()
    for patch,lower,upper in zip(case["patches"],names[:-1],names[1:],strict=True):
        patch.update(faces=faces[upper,"z-"],other=faces[lower,"z+"])
    meta.update(layer_node_ids=layers,rebuild=audit)
    mesh.update(nodes_m=xyz,tetrahedra=cells,material_ids=materials)
    heat.update(initial_K=temp,nodal_power_W=[0.]*len(xyz),fixed_K={})
    return _fixtures(case,bindings,faces,disp)


def resume(stage, times, stages, travel, rate, tolerance, yaw, refine_edges, meshes):
    bindings = stage.get("wear_bindings")
    if bindings is None:
        raise ValueError("rerun with wear_m3_J to record named wear bindings")
    clock = np.asarray(times,float)
    if (not stages or clock.shape != (len(stages)+1,) or clock[0] != 0
            or not np.isfinite(clock).all() or np.any(np.diff(clock)<=0)):
        raise ValueError("give increasing times_s from zero with one interval per stage")
    if rate is not None and (type(rate) not in (int,float) or not 0 <= rate < np.inf):
        raise ValueError("give nonnegative finite reentry_rate_per_s")
    if type(refine_edges) is not bool:
        raise ValueError("give boolean refine_edges")
    if yaw is not None and len(yaw) != len(stages):
        raise ValueError("give one yaw_rad map per stage")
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
    if meshes is not None and refine_edges:
        raise ValueError("choose meshes or refine_edges")
    args = template, bindings, row["structure"]["displacement_m"]
    replacement = (_split(*args, refine_edges) if meshes is None
                   else _replace(*args, meshes, tolerance))
    faces, restraints, row["structure"]["displacement_m"] = replacement
    layers = template["metadata"]["layer_node_ids"]
    names = list(layers)
    saved = {n:bindings["footprints"][n].get("yaw",0.) for n in names}
    history = [dict(result=previous, summary=[dict(time_s=0., travel_m={}, yaw_rad=saved)])]
    if rate is not None:
        from ._wear_domain import Domain, update
        domains = [Domain(previous, j, bindings["footprints"][upper], bindings["footprints"][names[j]],
                          patch["kt_Pa_m"], 0.)
                   for j, (upper, patch) in enumerate(zip(names[1:], template["patches"]))]
        if "off_seat" in bindings:
            for domain, snapshot in zip(domains, bindings["off_seat"], strict=True):
                domain.restore(snapshot)
            history[0]["restart_bindings"] = bindings
    for i,(loads, shifts) in enumerate(zip(stages,travel)):
        if not isinstance(shifts,dict) or set(shifts)-set(names):
            raise ValueError("key travel_m by layer name")
        angles = {} if yaw is None else yaw[i]
        if (not isinstance(angles, dict) or set(angles)-set(names)
                or any(type(a) not in (float,int) or not np.isfinite(a) for a in angles.values())):
            raise ValueError("give finite yaw_rad keyed by layer")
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
            angle = angles.get(name,0.)
            spec["yaw"] = saved[name]+angle
            if angle:
                center = layer_contact._center(spec)
                xyz[ids,:2] = center + (xyz[ids,:2]-center) @ layer_contact._spin(angle)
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
                                            None,False,footprints if yaw is not None else None,memory)
        step = layer_contact._solve(case)
        layer_contact._local_work(step,jump,history[-1] if i else None)
        step["summary"][0].update(time_s=time, travel_m=shifts, overlap_m2=overlaps,
                                   friction_history=report)
        if yaw is not None:
            step["summary"][0]["yaw_rad"] = {n:footprints[n]["yaw"] for n in names}
        if rate is not None:
            update(domains, step, names, footprints, rate)
        history.append(step)
    return dict(stages=history[1:],summary=[s["summary"][0] for s in history[1:]])
