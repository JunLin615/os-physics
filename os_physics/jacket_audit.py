"""Diagnostics for embedded cooling sheets. No modification of solid storage."""
from collections import Counter
import numpy as np
from ._halfplane import clip


def _area(a,b,tolerance):
    cross = np.cross(a[1]-a[0],a[2]-a[0])
    normal = cross/np.linalg.norm(cross)
    if np.max(abs((b-a[0])@normal)) > tolerance:
        return 0.
    axis = np.argmax(abs(normal))
    p = list(np.delete(a-a[0],axis,axis=1))
    q = np.delete(b-a[0],axis,axis=1)
    # Half-plane normals point toward the opposite corner.
    for i,(x,y) in enumerate(q):
        dx,dy = q[i-2]-q[i]
        u,v = q[i-1]-q[i]
        s = np.sign(dx*v-dy*u)
        if not s or not p:
            return 0.
        p = clip(p,s*(dy*x-dx*y),-s*dy,s*dx)
    if len(p)<3:
        return 0.
    x,y = np.asarray(p).T
    return float(.5*abs(x@np.roll(y,-1)-y@np.roll(x,-1))/abs(normal[axis]))


def audit(solids,jackets,triangulate,tolerance):
    if type(tolerance) not in (float,int) or not 0 <= tolerance < np.inf:
        raise ValueError("give a finite nonnegative audit_m plane tolerance")
    results = {}
    for name,body in solids.items():
        faces = [(j,np.asarray(entry["vertices_m"],float)) for j,entry in enumerate(jackets)
                 if entry.get("body")==name]
        if not faces:
            continue
        edges = Counter()
        overlaps = []
        volume = np.zeros(body.shape)
        dx = body.spacing[0]
        for pos,(j,a) in enumerate(faces):
            for k,b in faces[:pos]:
                area = _area(a,b,tolerance)
                if area:
                    overlaps.append(dict(indices=[k,j],area_m2=area))
            xyz = list(map(tuple,a))
            for u,v in zip(xyz,xyz[1:]+xyz[:1]):
                edges[u,v] += 1
            # Divergence theorem with x-flux equal to clipped distance
            # across each voxel, zero outside the corresponding yz column.
            n = np.cross(a[1]-a[0],a[2]-a[0])
            nx = n[0]/np.linalg.norm(n)
            cells,areas,centers = triangulate(body,a,centroids=True)
            for cell,area,x in zip(cells,areas,centers):
                i,y,z = np.unravel_index(cell,body.shape,order="F")
                volume[:i,y,z] += area*nx*dx
                volume[i,y,z] += area*nx*(x-body.origin[0]-i*dx)
        defects = sum(count!=1 or edges[v,u]!=1 for (u,v),count in edges.items())
        closed = not defects and not overlaps
        results[name] = dict(overlaps=overlaps,unpaired_or_repeated_directed_edges=defects,
            signed_cell_m3=volume.ravel(order="F").tolist() if closed else None,
            signed_volume_m3=float(volume.sum()) if closed else None,
            full_cell_m3=float(np.prod(body.spacing)), removed_m3=0.)
    return results
