"""Surviving fragments of physical surface gauges in material coordinates."""
import numpy as np

from .field_store import _box_index
from .overlap import _clip, _shape
from .partition_surfaces import _exterior, accepts


def _seed(reference,old,name,pair):
    rows = reference["faces"].get(name)
    if not rows or len({tuple(sorted(t)) for t in rows})!=len(rows):
        raise ValueError(f"select distinct initial gauge facets on {name}")
    for i,row in enumerate(rows):
        key = tuple(sorted(row))
        if key not in old or not accepts(pair,old[key][1]):
            raise ValueError(f"wrong gauge material or nonexterior face on {name}")
        yield dict(face=list(key),root=i,vertices_m=old[key][2])


def _area(tri):
    return float(np.linalg.norm(np.cross(tri[1]-tri[0],tri[2]-tri[0]))/2)


def _pieces(tri,n,t,m,axis,plane,tol,origin):
    if origin is not None:
        from ._partition_radial import clips
        yield from clips(tri,t,origin)
    elif n @ m>=1-1e-10 and np.max(abs((tri-t[0]) @ m))<=tol:
        target = np.delete(t-tri[0],axis,axis=1)
        inverse = np.linalg.inv(target[1:]-target[0])
        for a,clip in _clip(plane,target):
            weight = float(a/abs(n[axis]))
            yield weight,weight,_shape(target,inverse,clip)


def _prism(tri,n,target,m,center):
    """Integrate signed swept volume without subtracting large cone volumes."""
    # Reconstruct the donor patch from the receiver and its three rays.
    # Side faces are planar. Interpolating corresponding vertices gives
    # the same oriented boundary even when retreat changes sign.
    ray = target-center
    depth = ray @ n
    if np.min(depth)<=0:
        raise ValueError("unresolved gauge prism horizon")
    delta = (((tri[0]-target) @ n)/depth)[:,None]*ray
    normal = np.cross(target[1]-target[0],target[2]-target[0])
    orientation = np.sign(normal @ m)
    # Linear in triangle coordinates and quadratic in travel.
    value = 0.
    for t in (.5-.5/np.sqrt(3.),.5+.5/np.sqrt(3.)):
        a,b,c = target+t*delta
        value += orientation*np.cross(b-a,c-a) @ delta.mean(axis=0)/4
    return float(value)


def _gross(tri,n,target,m,center,parts,group,fragment):
    """Separate retreat and advance on each ray before adding radial routes."""
    from ._contact_envelope import _split

    # The positive depth denominator never changes sign inside a route.
    # A point lies below the old plane iff its ray moves inward.
    pieces = _split(np.eye(3),(tri[0]-target) @ n)
    for name,poly in zip(("retreat_m3","advance_m3"),pieces):
        value = 0.
        if poly is not None:
            for j in range(1,len(poly)-1):
                patch = poly[[0,j,j+1]] @ target
                volume = abs(_prism(tri,n,patch,m,center))
                value += volume
                if parts is not None and volume:
                    from ._partition_sweeps import wedge
                    parts.append(wedge(group,fragment,name,tri,n,patch,m,center))
        yield name,value


def track(reference,rebuilt,fields,gauges,step,previous,selection):
    """Intersect each retained fragment once with the next exposed skin."""
    if not isinstance(gauges,dict) or not gauges:
        raise ValueError("select named initial gauges")
    old,new = _exterior(reference),_exterior(rebuilt)
    keys = list(new)
    xyz = np.stack([new[k][2] for k in keys])
    candidates = _box_index(xyz.min(axis=1),xyz.max(axis=1))
    replaced = set(step.get("replace_cells") or [])
    tables,reports = {},{}
    for name,pair in gauges.items():
        source = (_seed(reference,old,name,pair) if previous is None
                  else previous["gauges"][name]["fragments"])
        origin = step.get("radial_origins_m",{}).get(name)
        atlas = isinstance(origin,dict)
        parts = selection.get(name)
        group = None
        if atlas:
            lookup = {tuple(sorted(t)):k for t,k in zip(reference["faces"][name],origin["before"])}
            if parts is None and len(origin["centers_m"])>1:
                parts = []
            targets_by_group = {}
            for t,k in zip(rebuilt["faces"][name],origin["after"]):
                targets_by_group.setdefault(k,[]).append(tuple(sorted(t)))
        elif origin is not None:
            from ._partition_radial import validate
            source = list(source)
            validate([np.asarray(p["vertices_m"]) for p in source],
                     [old[tuple(p["face"])][3] for p in source],origin)
            faces = [new[tuple(sorted(t))] for t in rebuilt["faces"][name]]
            validate([f[2] for f in faces],[f[3] for f in faces],origin)
            radial_keys = [tuple(sorted(t)) for t in rebuilt["faces"][name]]
        fragments,ledger = [],{}
        integral = np.zeros(5)
        for index,piece in enumerate(source):
            _,label,_,n,_ = old[tuple(piece["face"])]
            body,material = label
            tri = np.array(piece["vertices_m"])
            area = _area(tri)
            account = ledger.setdefault(material,dict(before_m2=0.,retained_m2=0.,lost_m2=0.))
            account["before_m2"] += area
            if label in (step.get("replace") or []):
                account["lost_m2"] += area
                continue
            axis = np.argmax(abs(n))
            plane = np.delete(tri-tri[0],axis,axis=1)
            tol = 1e-10*np.max(abs(plane))
            covered = mapped = 0.
            center = origin
            if atlas:
                group = lookup[tuple(piece["face"])]
                center = origin["centers_m"][group]
                radial_keys = list(targets_by_group.get(group,[]))
                for src,dst in origin.get("exchange",[]):
                    if src==group:
                        radial_keys.extend(targets_by_group[dst])
            targets = (radial_keys if origin is not None else
                       [keys[j] for j in sorted(candidates(tri.min(axis=0)-tol,tri.max(axis=0)+tol))])
            for face in targets:
                cell,tag,t,m,size = new[face]
                if tag!=label or cell in replaced:
                    continue
                for donor,weight,shape in _pieces(tri,n,t,m,axis,plane,tol,center):
                    if min(donor,weight)<=1e-12*min(area,size):
                        continue
                    if (body,material) not in tables:
                        f = fields[body][material]
                        values = np.column_stack((f["temperature_K"],f["displacement_m"]))
                        tables[body,material] = dict(zip(f["nodes"],values,strict=True))
                    v = shape.mean(axis=0) @ np.array([tables[body,material][k] for k in face])
                    integral += weight*np.r_[v,m @ v[1:]]
                    fragments.append(dict(face=list(face),parent=index,root=piece["root"],
                        vertices_m=(shape @ t).tolist(),material=material,area_m2=weight))
                    if center is not None:
                        volume = (donor*((tri[0]-center) @ n)-weight*((t[0]-center) @ m))/3
                        account["swept_m3"] = account.get("swept_m3",0.)+float(volume)
                        if atlas or parts is not None:
                            check = _prism(tri,n,shape @ t,m,center)
                            account["prism_m3"] = account.get("prism_m3",0.)+check
                            for key,value in _gross(tri,n,shape @ t,m,center,parts,
                                                    group,len(fragments)-1):
                                account[key] = account.get(key,0.)+value
                            key = "sum_abs_volume_difference_m3"
                            account[key] = account.get(key,0.)+abs(check-float(volume))
                    covered += donor
                    mapped += weight
            if covered>area*(1+1e-8):
                raise ValueError(f"excess gauge coverage on {name}")
            account["retained_m2"] += covered
            account["lost_m2"] += max(area-covered,0.)
            if origin is not None:
                account["mapped_m2"] = account.get("mapped_m2",0.)+mapped
        total = sum((v.get("mapped_m2",v["retained_m2"]) for v in ledger.values()),0.)
        mean = integral/total if total else None
        reports[name] = dict(pair=pair,materials=ledger,fragments=fragments,area_m2=total,
            status="retained" if total else "lost",
            mean_K=float(mean[0]) if total else None,
            mean_displacement_m=mean[1:4].tolist() if total else None,
            mean_normal_m=float(mean[4]) if total else None)
        if atlas:
            from ._partition_sweeps import audit
            reports[name]["radial_atlas"] = origin
            reports[name]["sweep_overlap"] = audit(parts)
    return reports
