"""Diagnostics for embedded cooling sheets and optional void removal."""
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


def audit(solids,jackets,triangulate,tolerance,subtract=False):
    if type(tolerance) not in (float,int) or not 0 <= tolerance < np.inf:
        raise ValueError("give a finite nonnegative audit_m plane tolerance")
    shell = subtract == "shell"
    results = {}
    for name,body in solids.items():
        faces = [(j,np.asarray(entry["vertices_m"],float)) for j,entry in enumerate(jackets)
                 if entry.get("body")==name]
        if not faces:
            continue
        if any(a.shape != (3,3) or not np.isfinite(a).all() for _,a in faces):
            raise ValueError("give three finite xyz vertices per heat triangle")
        edges = Counter()
        overlaps = []
        volume = np.zeros(body.shape)
        if subtract:
            if body.groups:
                raise ValueError("no embedded sheets on bodies with fluid cells")
            vertices = np.concatenate([t for _,t in faces])
            if (np.any(vertices<=body.origin) or
                    np.any(vertices>=body.origin+body.shape*body.spacing)):
                raise ValueError("keep the void strictly inside the solid")
            flux = np.zeros((3,len(body.initial)))
        dx = body.spacing[0]
        for pos,(j,a) in enumerate(faces):
            # Shell mode tests all intersections in exact arithmetic below.
            for k,b in ([] if shell else faces[:pos]):
                area = _area(a,b,tolerance)
                if area:
                    overlaps.append(dict(indices=[k,j],area_m2=area))
            xyz = list(map(tuple,a))
            for u,v in zip(xyz,xyz[1:]+xyz[:1]):
                edges[u,v] += 1
            # Divergence theorem with x-flux equal to clipped distance
            # across each voxel, zero outside the corresponding yz column.
            n = np.cross(a[1]-a[0],a[2]-a[0])
            if not 0 < np.linalg.norm(n) < np.inf:
                raise ValueError("give a nondegenerate heat triangle")
            nx = n[0]/np.linalg.norm(n)
            cells,areas,centers = triangulate(body,a,centroids=True,outward=shell)
            if subtract:
                normal = n/np.linalg.norm(n)
                if not shell and np.max((vertices-a[0])@normal)>tolerance:
                    raise ValueError("require a convex outward jacket shell")
                for axis in range(3):
                    plane = a[0,axis]
                    if np.all(a[:,axis]==plane):
                        planes = body.origin[axis]+np.arange(1,body.shape[axis])*body.spacing[axis]
                        if not shell and np.any(planes==plane):
                            raise ValueError("move coplanar jacket off the interior grid face")
                    np.add.at(flux[axis],cells,areas*normal[axis])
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
        if subtract:
            if not closed or volume.sum()<=0:
                raise ValueError("require closed outward jackets without overlaps")
            if shell:
                _simple_shell(np.array([a for _,a in faces]))
            _subtract(body,volume,flux,results[name],shell)
    return results


def _simple_shell(faces):
    """Require one connected oriented manifold, with one fan per vertex."""
    from ._embedding import _candidates, _edge_hits
    from fractions import Fraction

    fans = {}
    for tri in faces:
        for i, point in enumerate(tri):
            fans.setdefault(tuple(point), {})[tuple(tri[i-2])] = tuple(tri[i-1])
    pending = [next(iter(fans))]
    visited = set()
    while pending:
        vertex = pending.pop()
        if vertex in visited:
            continue
        visited.add(vertex)
        ring = fans[vertex].copy()
        v = next(iter(ring))
        while v in ring:
            pending.append(v)
            v = ring.pop(v)
        if ring:
            raise ValueError("pinched shell vertex")
    if len(visited) != len(fans):
        raise ValueError("require a single connected shell")
    exact = np.vectorize(Fraction, otypes=[object])(faces)
    for i,j in _candidates(faces):
        for a,b in ((exact[i],exact[j]),(exact[j],exact[i])):
            shared = [any(np.array_equal(p,q) for q in b) for p in a]
            for weights,_ in _edge_hits(a,b):
                if any(w and not common for w,common in zip(weights,shared)):
                    raise ValueError("self-intersection in jacket shell")


def _subtract(body,volume,flux,report,shell):
    # On each column the sum of signed shell projections through cell i
    # cancels the opening at the high face of i by the divergence theorem.
    full = report["full_cell_m3"]
    kept = 1-volume.ravel(order="F")/full
    axes = np.argmax(np.array(np.unravel_index(body.j,body.shape,order="F")) -
                     np.array(np.unravel_index(body.i,body.shape,order="F")),axis=0)
    for axis in range(3):
        end = flux[axis].reshape(body.shape,order="F").cumsum(axis=axis)
        select = axes==axis
        body.fraction[select] += end.ravel(order="F")[body.i[select]]*body.spacing[axis]/full
    if shell:
        report["zero_fraction_threshold"] = 1e-12
        report["face_fraction_before_rounding"] = body.fraction.tolist()
    for values in (kept,body.fraction):
        if shell:
            if np.any(values < -1e-12):
                raise ValueError("negative remaining shell fraction")
            values[values <= 1e-12] = 0.
        if (not shell and np.any(values<=1e-12)) or np.any(values>1+1e-12):
            raise ValueError("unresolved cut or fully removed cell or face")
        np.minimum(values,1.,out=values)
    body.capacity *= kept
    body.power *= kept
    for group in body.storage:
        group["mass_kg"] = (group["mass_kg"]*kept[np.array(group["nodes"])-body.start]).tolist()
    if shell:
        body.active = kept > 0
        body.internal = body.fraction > 0
        if np.any(body.internal & ~(body.active[body.i] & body.active[body.j])):
            raise ValueError("conducting face on an empty cell")
        nodes = np.cumsum(body.active)-1+body.start
        storage = []
        for item in body.storage:
            ids = np.array(item["nodes"])-body.start
            mask = body.active[ids]
            if mask.any():
                storage.append(dict(item,nodes=nodes[ids[mask]].tolist(),
                                    mass_kg=np.array(item["mass_kg"])[mask].tolist()))
        body.storage = storage
        indices = np.cumsum(body.internal)-1
        report["empty_cells"] = np.flatnonzero(~body.active).tolist()
    for contact in body.geometry.get("contacts",()):
        f = body.fraction[contact["link_index"]]
        if shell:
            if not f:
                raise ValueError("solid contact entirely removed by shell")
            contact["link_index"] = int(indices[contact["link_index"]])
        contact["area_m2"] *= f
        contact["resistance_K_W"] /= f
        contact["half_cell_K_W"] = [r/f for r in contact["half_cell_K_W"]]
    report.update(removed_m3=float(full*sum(1-kept)),solid_fraction=kept.tolist(),
                  conducting_faces=[dict(nodes=[int(i),int(j)],fraction=float(f))
                                    for i,j,f in zip(body.i,body.j,body.fraction) if f<1])
