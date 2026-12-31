"""Apply accepted incremental wear to labelled tetrahedra in material space."""
from itertools import combinations
import numpy as np

from . import _follower_clip
from .overlap import TRIANGLE_RULE


def _outward(mesh,name):
    owners = {}
    for cell in mesh["tetrahedra"]:
        for tri in combinations(sorted(cell),3):
            owners.setdefault(tri,[]).append(cell)
    x = np.asarray(mesh["nodes_m"])
    triangles = []
    for face in mesh["faces"][name]:
        cell, = owners[tuple(sorted(face))]
        tip, = set(cell)-set(face)
        a,b,c = x[face]
        triangles.append(face[::-1] if np.cross(b-a,c-a) @ (x[tip]-a)>0 else face)
    return np.asarray(triangles)


def _cut(mesh,patch,volume):
    triangles = _outward(mesh,patch)
    x = np.asarray(mesh["nodes_m"],float)
    a,b,c = x[triangles].transpose(1,0,2)
    vector = np.zeros_like(x)
    np.add.at(vector,triangles,np.cross(b-a,c-a)[:,None]/6)
    area = np.linalg.norm(vector,axis=1)
    if np.any(area[triangles]==0):
        raise ValueError("ambiguous surface normal")
    depth = np.divide(volume,area,out=np.zeros_like(volume),where=area>0)
    if np.any((depth>0)&(depth<=1e-10)):
        raise ValueError("wear within skin overlap tolerance, accumulate a longer interval")
    data = dict(mesh,faces=dict(mesh["faces"],**{patch:triangles.tolist()}))
    result = _follower_clip.layer(data,[patch],depth,volume.sum())
    if result is None:
        raise ValueError("unresolved wear volume")
    report,points,keep,faces,solid = result
    retained = np.flatnonzero(keep).tolist()
    index = retained+list(range(len(x),len(points)))
    lookup = {node:k for k,node in enumerate(index)}
    def renumber(ids):
        return [lookup[i] for i in ids]
    cells = []
    for _,cell in solid:
        t = points[cell]
        if np.linalg.det(t[1:]-t[0])<0:
            cell = [cell[1],cell[0],*cell[2:]]
        cells.append(renumber(cell))
    rebuilt = dict(frame=mesh["frame"],nodes_m=points[index].tolist(),tetrahedra=cells,
        faces={k:[renumber(tri) for tri in rows] for k,rows in faces.items()},
        cell_bodies=[mesh["cell_bodies"][j] for j,_ in solid],
        cell_regions=[mesh["cell_regions"][j] for j,_ in solid])
    report.update(retained_nodes=retained,nodal_m3=volume.tolist(),depth_m=depth.tolist())
    return rebuilt,report


def retreat(mesh,names,interval,surfaces=None):
    if not interval or "skin_history" not in interval:
        raise ValueError("retreat requires a carried follower interval")
    sources = {p["source"] for p in interval["skin_history"]["pairs"]
               if p.get("friction",{}).get("wear_m3_J") is not None}
    if not isinstance(names,list) or not names or len(set(names))!=len(names) or set(names)-sources:
        raise ValueError("list distinct wear sources")
    parents = list(range(len(mesh["tetrahedra"])))
    cuts = {}
    for source in names:
        patch = interval["contact_steps"][0]["registration"]["patches"][source][0]
        triangles = _outward(mesh,patch)
        volume = np.zeros(len(mesh["nodes_m"]))
        for step in interval["contact_steps"]:
            for sample in step["contact"]["samples"]:
                if sample["source"]==source and sample.get("wear_m3"):
                    shape = sample.get("source_shape",TRIANGLE_RULE[sample["quadrature"]%3])
                    volume[triangles[sample["face"]]] += np.asarray(shape)*sample["wear_m3"]
        if volume.any():
            # A measurement may duplicate a subset of the cutting patch.
            # Remove these labels only while clipping and restore by edge
            # ancestry. A cap on an ambiguous seam must not jump zones.
            whole = {tuple(sorted(t)) for t in triangles.tolist()}
            aliases = {}
            for name in surfaces or {}:
                if name==patch:
                    continue
                subset = {tuple(sorted(t)) for t in mesh["faces"][name]}
                if subset<=whole:
                    aliases[name] = subset
            data = dict(mesh,faces={k:v for k,v in mesh["faces"].items() if k not in aliases})
            mesh,report = _cut(data,patch,volume)
            if aliases:
                from ._partition_facets import lineage
                _,roots = lineage(data,{"layer":report})
                incident = {}
                for face in whole:
                    for i in face:
                        incident.setdefault(i,set()).add(face)
                for name,subset in aliases.items():
                    children = []
                    for tri in mesh["faces"][patch]:
                        base = {roots[i] for i in tri}
                        hits = set.intersection(*(incident.get(i,set()) for i in base))
                        if hits & subset:
                            if hits-subset:
                                raise ValueError(f"ambiguous wear seam on {name}")
                            children.append(tri)
                    if not children:
                        raise ValueError(f"missing wear surface {name}")
                    mesh["faces"][name] = children
            parents = [parents[j] for j in report["parent_cells"]]
            cuts[source] = dict(report,patch=patch,aliases=sorted(aliases),requested_m3=float(volume.sum()))
    return dict(rebuilt=mesh,cuts=cuts,parent_cells=parents)


def audit(result,retreat):
    for name,cut in retreat["cuts"].items():
        rows = list(result["materials"][name].values())
        removed = sum(r["removed_m3"] for r in rows)
        added = sum(r["added_m3"] for r in rows)
        error = removed-cut["requested_m3"]
        cut.update(removed_m3=removed,added_m3=added,volume_error_m3=error,
                   chip_J=sum(r["removed_J"] for r in rows))
        if max(abs(error),abs(added))>1e-6*cut["requested_m3"]:
            raise ValueError(f"unresolved wear transfer on {name}: {cut}")


def restrict(a,b,src,t,u,cap,datum,parents):
    """Restrict affine fields and cell constants exactly on child tetrahedra."""
    from ._remap import _cells
    from ._partition_memory import _read
    lookup = {i:j for j,i in enumerate(a["cells"])}
    parent = np.array([lookup[parents[i]] for i in b["cells"]])
    cells,left,vol = _cells(a)
    dst,right,size = _cells(b)
    old = left[parent]
    tail = np.linalg.solve((old[:,1:]-old[:,:1]).transpose(0,2,1),
                           (right-old[:,:1]).transpose(0,2,1)).transpose(0,2,1)
    shape = np.concatenate((1-tail.sum(axis=2,keepdims=True),tail),axis=2)
    if not shape.min()>=-1e-10:
        raise ValueError("child outside parent after wear")
    def trace(values):
        result = np.zeros((len(b["nodes"]),values.shape[1]))
        result[dst] = shape @ values[cells[parent]]
        return result.tolist()
    temp = np.array(trace(t[:,None])).ravel()
    dest = dict(nodes=b["nodes"],temperature_K=temp.tolist(),displacement_m=trace(u))
    if "memory" in src:
        v,e,keys = _read(src,a)
        dest["memory"] = dict(velocity_m_s=trace(v),eigenstrain=e[parent,:6].tolist(),
            internal={k:e[parent,6+i].tolist() for i,k in enumerate(keys)})
    before = float(cap*(vol @ (t[cells]-datum).mean(axis=1)))
    after = float(cap*(size @ (temp[dst]-datum).mean(axis=1)))
    return dict(before_J=before,retained_J=after,after_J=after,removed_J=before-after,
        added_J=0.,imbalance_J=0.,removed_m3=float(vol.sum()-size.sum()),added_m3=0.,
        retained_m3=float(size.sum()),source_m3=float(vol.sum()),target_m3=float(size.sum()),
        parent_cells=parent.tolist()),dest
