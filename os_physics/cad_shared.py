"""Partition all touching STEP bodies together and recover independent P1 skins."""
from collections import defaultdict
import hashlib
from pathlib import Path
import re
import tempfile

import numpy as np

from . import cad, gmsh


def _fragment(kernel, volumes, axis, cuts):
    model = kernel.model
    occ = model.occ
    box = np.asarray([occ.getBoundingBox(*v) for v in volumes.values()])
    lo,hi = box[:,:3].min(axis=0),box[:,3:].max(axis=0)
    radius = float(max(hi-lo))
    planes = []
    for h in cuts:
        if not lo[axis] < h < hi[axis]:
            raise ValueError("cut outside STEP bounds")
        center = (lo+hi)/2
        center[axis] = h
        tag = occ.addRectangle(*(center-[radius,radius,0]),2*radius,2*radius)
        if axis != 2:
            occ.rotate([(2,tag)],*center,*np.eye(3)[1-axis],np.pi/2)
        planes.append((2,tag))
    first,*rest = volumes.values()
    _, children = occ.fragment([first],rest+planes)
    owners = {}
    for name, group in zip(volumes,children[:len(volumes)],strict=True):
        if not group or any(d != 3 for d,_ in group):
            raise ValueError("missing volume after partition")
        for entity in group:
            if entity in owners:
                raise ValueError("overlapping STEP solids")
            owners[entity] = name
    occ.synchronize()
    incidence = defaultdict(list)
    for entity,name in owners.items():
        for _,tag in model.getBoundary([entity],oriented=False):
            incidence[tag].append(name)
    # A cutting rectangle extends outside the solid. Mesh only the retained faces.
    occ.remove([(2,t) for _,t in model.getEntities(2) if t not in incidence],recursive=True)
    occ.synchronize()
    groups = defaultdict(list)
    for tag,names in incidence.items():
        if len(names)>2:
            raise ValueError("non-manifold interface")
        if len(names)==2 and names[0]==names[1]:
            continue
        band = int(np.searchsorted(cuts,occ.getCenterOfMass(2,tag)[axis],side="right"))
        groups[tuple(sorted(names)),band].append(tag)
    return owners,groups


def _signature(model, tag):
    occ = model.occ
    return dict(surface=model.getType(2,tag), area_mm2=occ.getMass(2,tag),
                center_mm=list(occ.getCenterOfMass(2,tag)), bounds_mm=list(occ.getBoundingBox(2,tag)))


def _matches(row, target, distance, area):
    if set(target)!=set(row) or not 0 < target["area_mm2"] < np.inf:
        raise ValueError("use a complete CAD face signature")
    for field in ("center_mm", "bounds_mm"):
        value = np.asarray(target[field],float)
        if value.shape!=(len(row[field]),) or not np.isfinite(value).all():
            raise ValueError("need finite CAD center and bounds")
        if np.max(abs(row[field]-value)) > distance:
            return False
    return row["surface"]==target["surface"] and abs(row["area_mm2"]-target["area_mm2"]) <= area


def _bind(model, groups, names, ports):
    """Resolve every selector against the original catalogue, independent of input order."""
    used = {}
    for label,spec in ports.items():
        if (not re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]*",label)
                or label.startswith("patch_") or label in names):
            raise ValueError(f"reserved or invalid CAD port name {label}")
        if (set(spec)!={"bodies","band","faces","tolerance_mm","tolerance_mm2"}
                or not spec["faces"] or type(spec["band"]) is not int
                or not 0 <= spec["tolerance_mm"] < np.inf
                or not 0 <= spec["tolerance_mm2"] < np.inf):
            raise ValueError(f"need owners, band, CAD faces and tolerances for {label}")
        key = tuple(sorted(spec["bodies"])),spec["band"]
        for face in spec["faces"]:
            hits = [t for t in groups.get(key,()) if _matches(_signature(model,t),face,
                    spec["tolerance_mm"],spec["tolerance_mm2"])]
            if len(hits)!=1:
                raise ValueError(f"CAD port {label} matched {len(hits)} faces, expected one")
            if hits[0] in used:
                raise ValueError(f"CAD face reused by {used[hits[0]]} and {label}")
            used[hits[0]] = label
    selected = defaultdict(list)
    for (pair,band),tags in groups.items():
        for tag in tags:
            selected[pair,band,used.get(tag,"")].append(tag)
    return selected


def _export(kernel, owners, groups, folder, frame, names):
    model = kernel.model
    occ = model.occ
    output = {}
    geo = {}
    labels = {}
    for index,((pair,band,port),tags) in enumerate(sorted(groups.items())):
        key = port or f"patch_{index}"
        labels[key] = dict(bodies=list(pair),band=band,
                           cad_m2=sum(occ.getMass(2,t) for t in tags)*1e-6,
                           faces=[_signature(model,t) for t in tags],
                           surfaces=[model.getType(2,t) for t in tags])
    for name in names:
        volumes = [t for (_,t),body in owners.items() if body==name]
        model.addPhysicalGroup(3,volumes,name=name)
        for label,((pair,_,_),tags) in zip(labels,sorted(groups.items()),strict=True):
            if name in pair:
                model.addPhysicalGroup(2,tags,name=label)
        path = Path(folder)/"body.msh"
        kernel.write(str(path))
        for dim,tag in model.getPhysicalGroups():
            model.removePhysicalName(model.getPhysicalName(dim,tag))
        model.removePhysicalGroups()
        mesh = dict(text=path.read_text(),length_m=.001,frame=frame)
        body = geo[name] = gmsh.read(**mesh)
        if body["unlabelled_faces"]:
            raise ValueError("missing exterior triangles")
        cells = np.asarray(body["nodes_m"])[body["tetrahedra"]]
        output[name] = dict(mesh=mesh,patches=body["patches"],
                            volume_m3=float(np.linalg.det(cells[:,1:]-cells[:,:1]).sum()/6))
    for key,row in labels.items():
        a,*rest = row["bodies"]
        row["mesh_m2"] = geo[a]["patches"][key]["area_m2"]
        if rest:
            b, = rest
            left,right = geo[a],geo[b]
            index = {tuple(right["nodes_m"][i]):i for i in right["node_sets"][key]}
            pairs = {i:index.get(tuple(left["nodes_m"][i])) for i in left["node_sets"][key]}
            if None in pairs.values() or len(set(pairs.values()))!=len(right["node_sets"][key]):
                raise ValueError("shared interface nodes disagree")
            # Require opposite orientation up to a cyclic permutation.
            def orient(tri):
                return min(tuple(tri[i:]+tri[:i]) for i in range(3))
            mapped = {orient([pairs[i] for i in reversed(t)]) for t in left["faces"][key]}
            if mapped != {orient(t) for t in right["faces"][key]}:
                raise ValueError("incompatible shared triangles")
            row["node_pairs"] = [[i,j] for i,j in pairs.items()]
    return dict(bodies=output,patches=labels)


def prepare(step, *, frame, bodies, size_mm, axis="z", cuts_mm=(), ports=None, min_size_mm=None):
    """Use the exact solid signatures of cad.prepare(step), in the STEP frame."""
    import gmsh as kernel

    cuts = np.asarray(cuts_mm,float)
    if (axis not in ("x","y","z") or cuts.ndim!=1 or not np.isfinite(cuts).all()
            or np.any(np.diff(cuts)<=0) or not 0 < size_mm < np.inf):
        raise ValueError("give a Cartesian axis, increasing cuts and positive mesh size in mm")
    if min_size_mm is not None and not 0 < min_size_mm <= size_mm:
        raise ValueError("require 0 < min_size_mm <= size_mm")
    data = Path(step).read_bytes()
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp)/"input.step"
        path.write_bytes(data)
        catalog = cad.prepare(path)
        if ("solids" not in catalog or len(bodies)!=len(catalog["solids"])
                or any(not re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]*",k) or k.startswith("patch_")
                       for k in bodies)):
            raise ValueError("name every solid in one multi-solid STEP")
        ordered = []
        for entry in catalog["solids"]:
            hits = [name for name,spec in bodies.items() if spec==entry["solid"]]
            if len(hits)!=1 or hits[0] in ordered:
                raise ValueError("require unique matching STEP signatures")
            ordered.append(hits[0])
        kernel.initialize([],readConfigFiles=False,interruptible=False)
        try:
            kernel.option.setNumber("General.Terminal",0)
            kernel.option.setString("Geometry.OCCTargetUnit","MM")
            entities = kernel.model.occ.importShapes(str(path))
            kernel.model.occ.synchronize()
            volumes = dict(zip(ordered,entities,strict=True))
            for name,entity in volumes.items():
                occ = kernel.model.occ
                sig = bodies[name]
                if (occ.getMass(*entity) != sig["volume_mm3"]
                        or list(occ.getCenterOfMass(*entity)) != sig["center_mm"]
                        or list(occ.getBoundingBox(*entity)) != sig["bounds_mm"]
                        or kernel.model.getEntityName(*entity) != sig["label"]):
                    raise ValueError("STEP signature changed on import")
            owners,groups = _fragment(kernel,volumes,"xyz".index(axis),cuts)
            groups = _bind(kernel.model,groups,ordered,{} if ports is None else ports)
            kernel.option.setNumber("Mesh.MeshSizeMax",size_mm)
            if min_size_mm is not None:
                kernel.option.setNumber("Mesh.MeshSizeMin",min_size_mm)
            kernel.option.setNumber("Mesh.MshFileVersion",2.2)
            kernel.model.mesh.generate(3)
            out = _export(kernel,owners,groups,temp,frame,ordered)
            if min_size_mm is not None:
                out["min_size_mm"] = min_size_mm
        finally:
            kernel.finalize()
    return dict(frame=frame,step_sha256=hashlib.sha256(data).hexdigest(),gmsh=kernel.__version__,
                signatures=bodies,axis=axis,cuts_mm=cuts.tolist(),size_mm=size_mm,ports=ports,**out)


def _trace(mesh, label):
    ids = np.asarray(mesh["faces"][label])
    tri = np.asarray(mesh["nodes_m"])[ids]
    edges = tri[:, 1:]-tri[:, :1]
    cross = np.cross(edges[:, 0], edges[:, 1])
    size = np.linalg.norm(cross, axis=1)
    return dict(ids=ids, tri=tri, dual=np.linalg.pinv(edges), normal=cross/size[:, None],
                area=size/2, center=np.average(tri.mean(axis=1), axis=0, weights=size))


def _nearest(point, trace):
    """Nearest point on the union of closed triangles, including edge and vertex hits."""
    tri = trace["tri"]
    uv = np.einsum("ij,ijk->ik", point-tri[:, 0], trace["dual"])
    shape = np.column_stack([1-uv.sum(axis=1), uv])
    outside = (shape < 0).any(axis=1)
    if outside.any():
        subset = tri[outside]
        edges = np.roll(subset, -1, axis=1)-subset
        t = np.clip(((point-subset)*edges).sum(axis=2)/(edges**2).sum(axis=2), 0., 1.)
        nearest = subset+t[:, :, None]*edges
        rows = np.arange(len(subset))
        k = np.argmin(((nearest-point)**2).sum(axis=2), axis=1)
        weights = t[rows, k, None]
        shape[outside] = (1-weights)*np.eye(3)[k]+weights*np.eye(3)[(k+1)%3]
    distances = np.linalg.norm(np.einsum("ij,ijk->ik", shape, tri)-point, axis=1)
    j = int(np.argmin(distances))
    return float(distances[j]), j, shape[j].tolist()


def _coverage(first, second, distance, cosine):
    from .overlap import TRIANGLE_RULE
    missed = 0.
    peak = None
    worst_cos = 1.
    for i, triangle in enumerate(first["tri"]):
        for q, point in enumerate(TRIANGLE_RULE @ triangle):
            d, j, v = _nearest(point, second)
            c = float(first["normal"][i] @ second["normal"][j])
            worst_cos = min(c, worst_cos)
            if d > distance or c < cosine:
                missed += first["area"][i]/3
            if peak is None or peak["distance_m"] < d:
                peak = dict(distance_m=d, face=i, sample=q, point_m=point.tolist(),
                            target_nodes=second["ids"][j].tolist(), target_shape=v)
    return dict(unmatched_m2=float(missed), peak=peak, min_cosine=worst_cos)


def audit(before, after, *, bindings, distance_m, min_cosine):
    """Compare named CAD load and fixture footprints in a fixed frame, offline."""
    from .overlap import _array
    if (not bindings or before["frame"] != after["frame"] or not 0 <= distance_m < np.inf
            or not -1 <= min_cosine <= 1):
        raise ValueError("need bindings, common frame, distance and normal cosine limits")
    cache = {}
    result = {}
    for name, spec in bindings.items():
        if set(spec)-{"body","before","after","force_N","power_W"}:
            raise ValueError("unknown CAD binding key")
        body = spec["body"]
        force = _array(spec.get("force_N", [0,0,0]), (3,), "force_N")
        power = float(_array(spec.get("power_W", 0.), (), "power_W"))
        report = result[name] = {}
        traces = []
        for side, geometry in (("before", before), ("after", after)):
            label = spec[side]
            if label not in (geometry["ports"] or {}):
                raise ValueError(f"{side} needs a named CAD port")
            patch = geometry["patches"][label]
            if body not in patch["bodies"]:
                raise ValueError(f"{side} port owner mismatch")
            if (side, body) not in cache:
                mesh = gmsh.read(**geometry["bodies"][body]["mesh"])
                if mesh["frame"] != geometry["frame"]:
                    raise ValueError("inconsistent mesh frame")
                cache[side, body] = mesh
            tr = _trace(cache[side, body], label)
            traces.append(tr)
            area = float(tr["area"].sum())
            report[side] = dict(port=label, owners=patch["bodies"], cad_m2=patch["cad_m2"],
                                mesh_m2=area, centroid_m=tr["center"].tolist(),
                                moment_Nm=np.cross(tr["center"], force).tolist(),
                                traction_Pa=(force/area).tolist(), flux_W_m2=power/area)
        old, new = traces
        delta = new["center"]-old["center"]
        report.update(body=body, force_N=force.tolist(), power_W=power,
                      owners_changed=report["before"]["owners"] != report["after"]["owners"],
                      centroid_shift_m=delta.tolist(), moment_change_Nm=np.cross(delta,force).tolist(),
                      forward=_coverage(old,new,distance_m,min_cosine),
                      reverse=_coverage(new,old,distance_m,min_cosine))
    return dict(frame=before["frame"], step_sha256=[g["step_sha256"] for g in (before, after)],
                distance_m=distance_m, min_cosine=min_cosine, bindings=result)


def bonded(geometry, *, regions, interfaces, ports):
    """Build a single conforming P1 domain by identifying declared interface nodes."""
    patches = geometry["patches"]
    shared = {k for k, p in patches.items() if len(p["bodies"]) == 2}
    if set(interfaces) != shared or len(interfaces) != len(shared):
        raise ValueError("declare every shared face exactly once as perfectly bonded")
    if (not ports or set(ports)-set(geometry["ports"] or {}) or shared.intersection(ports)
            or len(set(ports)) != len(ports)):
        raise ValueError("select distinct named exterior ports")
    if (regions.keys() != geometry["bodies"].keys()
            or any(not isinstance(k,str) or not k.strip() for k in regions.values())):
        raise ValueError("assign a material name to each STEP body")
    nodes, cells, materials, owners = [], [], [], []
    local, meshes, faces = {}, {}, {}
    for body in sorted(regions):
        mesh = meshes[body] = gmsh.read(**geometry["bodies"][body]["mesh"])
        if mesh["frame"] != geometry["frame"] or set(mesh["cell_regions"]) != {body}:
            raise ValueError("inconsistent STEP body or frame")
        local[body] = np.arange(len(mesh["nodes_m"])) + len(nodes)
        nodes.extend(mesh["nodes_m"])

    parent = list(range(len(nodes)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for key in interfaces:
        patch = patches[key]
        a, b = patch["bodies"]
        pairs = patch["node_pairs"]
        for side, body in enumerate((a,b)):
            indices = sorted(pair[side] for pair in pairs)
            if indices != sorted(meshes[body]["node_sets"][key]):
                raise ValueError("incomplete shared node pairing")
        for i, j in pairs:
            p, q = int(local[a][i]), int(local[b][j])
            if nodes[p] != nodes[q]:
                raise ValueError("inconsistent shared node coordinates")
            parent[root(q)] = root(p)
    # Preserve stable body and vertex order regardless of interface iteration order.
    merged, lookup = [], {}
    for i, point in enumerate(nodes):
        if root(i) not in lookup:
            lookup[root(i)] = len(merged)
            merged.append(point)
    if len({tuple(x) for x in merged}) != len(merged):
        raise ValueError("coincident nodes outside declared bonds")
    for body, mesh in meshes.items():
        ids = np.array([lookup[root(i)] for i in local[body]])
        local[body] = ids.tolist()
        block = ids[mesh["tetrahedra"]].tolist()
        cells.extend(block)
        materials.extend([regions[body]]*len(block))
        owners.extend([body]*len(block))
    for key in ports:
        body, = patches[key]["bodies"]
        faces[key] = np.array(local[body])[meshes[body]["faces"][key]].tolist()
    return dict(frame=geometry["frame"], nodes_m=merged, tetrahedra=cells,
                cell_regions=materials, faces=faces, cell_bodies=owners, body_nodes=local,
                step_sha256=geometry["step_sha256"], regions=dict(regions),
                port_bodies={k:patches[k]["bodies"][0] for k in ports})


def transfer(reference, rebuilt, *, temperature_K, displacement_m, capacity_J_m3K,
             reference_K, coverage_rtol=1e-8):
    """Rebuild a bonded STEP assembly while preserving body-specific volume checks."""
    from . import rebuild_p1
    if (reference["regions"] != rebuilt["regions"]
            or reference["port_bodies"] != rebuilt["port_bodies"]):
        raise ValueError("retain named materials and exterior port owners")
    # Separate even two solids made from the same material during intersection.
    capacity = {k:capacity_J_m3K[m] for k,m in reference["regions"].items()}
    def labelled(mesh):
        return dict(mesh, cell_regions=mesh["cell_bodies"])
    result = rebuild_p1.solve(reference=labelled(reference), rebuilt=labelled(rebuilt),
                              temperature_K=temperature_K, displacement_m=displacement_m,
                              capacity_J_m3K=capacity, reference_K=reference_K,
                              coverage_rtol=coverage_rtol)
    result["step_sha256"] = [m["step_sha256"] for m in (reference,rebuilt)]
    result["bodies"] = {}
    for body, nodes in rebuilt["body_nodes"].items():
        ids = np.flatnonzero(np.array(rebuilt["cell_bodies"]) == body)
        result["bodies"][body] = dict(
            material=rebuilt["regions"][body],
            initial_K=np.asarray(result["initial_K"])[nodes].tolist(),
            displacement_m=np.asarray(result["displacement_m"])[nodes].tolist(),
            intersection_J=float(np.asarray(result["intersection_J"])[ids].sum()),
            assembled_J=float(np.asarray(result["assembled_J"])[ids].sum()))
    return result


def solid_input(mesh, *, materials, fixed_axes, temperature_K, reference_K, forces_N=None):
    """Resolve a bonded mesh, uniform port totals and nodal temperatures for solid.solve."""
    from .overlap import _array
    if set(mesh["cell_regions"]) != set(materials) or not 0 < reference_K < np.inf:
        raise ValueError("supply every named material and a positive reference_K")
    n = len(mesh["nodes_m"])
    values = _array(temperature_K, (n,), "nodal temperature_K")
    if np.any(values <= 0):
        raise ValueError("require positive nodal temperatures")
    fixed = set()
    for key, axes in fixed_axes.items():
        if not axes or any(type(k) is not int or k not in range(3) for k in axes):
            raise ValueError("specify fixed axes from 0,1,2")
        fixed.update(3*int(i)+k for i in np.unique(mesh["faces"][key]) for k in axes)
    loads = np.zeros((n,3))
    for key, force in (forces_N or {}).items():
        trace = _trace(mesh,key)
        weights = np.repeat(trace["area"]/(3*trace["area"].sum()), 3)
        np.add.at(loads,trace["ids"].ravel(),weights[:, None]*_array(force,(3,),"force_N"))
    ids = {k:i for i,k in enumerate(sorted(materials))}
    return dict(frame=mesh["frame"], nodes_m=mesh["nodes_m"], tetrahedra=mesh["tetrahedra"],
                materials=[materials[k] for k in ids], fixed=sorted(fixed),
                material_ids=[ids[k] for k in mesh["cell_regions"]],
                loads_N=loads.tolist(), delta_K=(values-reference_K).tolist())


def reshape(reference, rebuilt, *, temperature_K, capacity_J_m3K, reference_K,
            added_K, coverage_rtol=1e-8, displacement_m=None, added_displacement_m=None):
    """Account for thermal material removal and addition between two bonded meshes."""
    from .cad_reshape import reshape as project
    return project(reference, rebuilt, temperature_K=temperature_K,
                   capacity_J_m3K=capacity_J_m3K, reference_K=reference_K,
                   added_K=added_K, coverage_rtol=coverage_rtol, displacement_m=displacement_m,
                   added_displacement_m=added_displacement_m)
