"""Clip a P1 wear layer against existing tetrahedra, including wall creases."""
from itertools import combinations
import shlex

import numpy as np
from scipy.optimize import brentq

from . import gmsh


def _fan(poly):
    poly = list(dict.fromkeys(poly))
    if len(poly)<3:
        return
    i = poly.index(min(poly))
    p = poly[i:]+poly[:i]
    for a,b in zip(p[1:],p[2:]):
        yield [p[0],a,b]


def _topology(cells,sign,edges):
    # Pull from the smallest global vertex. Adjacent cells then induce the
    # same diagonal on a clipped quadrilateral, independent of winding.
    for j,cell in enumerate(cells):
        a,b = [[i for i in cell if sign[i]==side] for side in (True,False)]
        if not b:
            yield j,[cell],[]
        elif a:
            cuts = [[edges[tuple(sorted((u,v)))] for v in b] for u in a]
            cap = cuts[0]+cuts[1][::-1] if len(a)==2 else sum(cuts,[])
            faces = [_clip(face,sign,edges) for face in combinations(cell,3)]
            root = min(a+cap)
            parts = [[root,*tri] for face in faces+[cap] if root not in face
                     for tri in _fan(face)]
            yield j,parts,list(_fan(cap))


def _clip(face,sign,edges):
    result = []
    for i,v in enumerate(face):
        u = face[i-1]
        if sign[u]!=sign[v]:
            result.append(edges[tuple(sorted((u,v)))])
        if sign[v]:
            result.append(v)
    return result


def _write(spec,data,points,keep,faces,solid):
    if "placement" in spec:
        p = spec["placement"]
        points = np.linalg.solve(np.asarray(p["axes"]).T,(points-p["origin_m"]).T).T
    lines = [s.strip() for s in spec["text"].splitlines() if s.strip()]
    start = lines.index("$PhysicalNames")
    labels = lines[start:lines.index("$EndPhysicalNames")+1]
    groups = {name:int(tag) for _,tag,name in map(shlex.split,labels[2:-1])}
    old = data["node_tags"]
    tags = old+list(range(max(old)+1,max(old)+1+len(points)-len(old)))
    nodes = [" ".join([str(tags[i]),*map(str,p)]) for i,p in enumerate(points/spec["length_m"])
             if i>=len(old) or keep[i]]
    entities,original = {},{}
    for line in lines[lines.index("$Elements")+2:lines.index("$EndElements")]:
        number,kind,count,*rest = map(int,line.split())
        key = kind,rest[0]
        if entities.setdefault(key,rest[:count])!=rest[:count]:
            raise ValueError("clip requires a single geometric entity per physical group")
        original[key,tuple(sorted(rest[count:]))] = number
    latest = max(original.values())
    elements = []
    def emit(kind,name,ids):
        nonlocal latest
        key = kind,groups[name]
        connectivity = [tags[i] for i in ids]
        number = original.get((key,tuple(sorted(connectivity))))
        if number is None:
            latest += 1
            number = latest
        values = [number,kind,len(entities[key]),*entities[key],*connectivity]
        elements.append(" ".join(map(str,values)))
    for name,group in faces.items():
        for tri in group:
            emit(2,name,tri)
    for j,cell in solid:
        corners = points[cell]
        if np.linalg.det(corners[1:]-corners[0])<0:
            cell = [cell[1],cell[0],*cell[2:]]
        emit(4,data["cell_regions"][j],cell)
    text = "\n".join(["$MeshFormat","2.2 0 8","$EndMeshFormat",*labels,
                      "$Nodes",str(len(nodes)),*nodes,"$EndNodes",
                      "$Elements",str(len(elements)),*elements,"$EndElements"])
    gmsh.read(**dict(spec,text=text))
    spec["text"] = text


def layer(data,groups,depth,requested):
    if len(groups)!=1:
        raise ValueError("clip one named wear patch per body")
    name, = groups
    x = np.asarray(data["nodes_m"])
    cells = data["tetrahedra"]
    patch = np.asarray(data["faces"][name])
    keep = np.ones(len(x),bool)
    keep[patch] = False
    if np.any(depth[~keep]<0) or any(not keep[c].any() for c in cells):
        raise ValueError("clip needs nonnegative depths on patch and an interior layer")
    if any(not keep[tri].any() for k,rows in data["faces"].items() if k!=name for tri in rows):
        raise ValueError("other labelled surfaces cannot be consumed by the wear patch")
    pairs = sorted({(i,j) for c in cells for i,j in combinations(sorted(c),2) if keep[i]!=keep[j]})
    # Treat the entire labelled patch as outside for connectivity. On a
    # zero-depth edge the intersection IS the old patch vertex. Pulling
    # after identification gives a common diagonal on shared faces.
    edges = {}
    active = []
    for pair in pairs:
        i,j = pair
        site = j if keep[i] else i
        if depth[site]:
            edges[pair] = len(x)+len(active)
            active.append(pair)
        else:
            edges[pair] = site
    pairs = active
    if not pairs:
        raise ValueError("no interior connection to worn nodes")
    faces = {key:[tri for face in rows for tri in _fan(_clip(face,keep,edges))]
             for key,rows in data["faces"].items()}
    solid = []
    for j,pieces,cap in _topology(cells,keep,edges):
        solid.extend((j,c) for c in pieces)
        faces[name].extend(cap)
    chips = np.array([c for _,parts,_ in _topology(cells,~keep,edges) for c in parts if len(set(c))==4])
    i,j = np.array([(b,a) if keep[a] else (a,b) for a,b in pairs]).T
    # A continuous scalar field throughout the first layer. Vertex normals
    # define the positive distance on the interior endpoints.
    a,b,c = x[patch].transpose(1,0,2)
    normals = np.zeros_like(x)
    np.add.at(normals,patch,np.cross(b-a,c-a)[:,None])
    n = normals[i]/np.linalg.norm(normals[i],axis=1)[:,None]
    distance = np.einsum("ij,ij->i",n,x[i]-x[j])
    if np.any(distance<=0):
        raise ValueError("interior edges must point inward")
    total = np.bincount(j,distance,minlength=len(x))
    h = total[j]/np.bincount(j)[j]

    def points(scale):
        w = scale*depth[i]/(h+scale*depth[i])
        return np.vstack((x,x[i]+w[:,None]*(x[j]-x[i])))

    def volume(scale):
        tetra = points(scale)[chips]
        return np.abs(np.linalg.det(tetra[:,1:]-tetra[:,:1])).sum()/6

    if not chips.size or volume(1.)==0:
        return None
    upper = 1.
    while volume(upper)<requested:
        upper *= 2
        if upper>1e8:
            raise ValueError("exhausted wear layer")
    scale = brentq(lambda s:volume(s)-requested,0.,upper)
    keep |= depth==0
    report = dict(resolved=True,swept_m3=float(volume(scale)),scale=scale,
                  parent_cells=[k for k,_ in solid],cut_edges=[list(pair) for pair in pairs])
    return report,points(scale),keep,faces,solid


def retreat(spec,data,groups,depth,requested):
    result = layer(data,groups,depth,requested)
    if result is None:
        return dict(resolved=False,swept_m3=0.)
    report,*geometry = result
    _write(spec,data,*geometry)
    return report
