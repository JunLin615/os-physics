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


def prepare(step, *, frame, bodies, size_mm, axis="z", cuts_mm=(), ports=None):
    """Use the exact solid signatures of cad.prepare(step), in the STEP frame."""
    import gmsh as kernel

    cuts = np.asarray(cuts_mm,float)
    if (axis not in ("x","y","z") or cuts.ndim!=1 or not np.isfinite(cuts).all()
            or np.any(np.diff(cuts)<=0) or not 0 < size_mm < np.inf):
        raise ValueError("give a Cartesian axis, increasing cuts and positive mesh size in mm")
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
            kernel.option.setNumber("Mesh.MshFileVersion",2.2)
            kernel.model.mesh.generate(3)
            out = _export(kernel,owners,groups,temp,frame,ordered)
        finally:
            kernel.finalize()
    return dict(frame=frame,step_sha256=hashlib.sha256(data).hexdigest(),gmsh=kernel.__version__,
                signatures=bodies,axis=axis,cuts_mm=cuts.tolist(),size_mm=size_mm,ports=ports,**out)
