"""Rebind persistent external material patches by bidirectional overlap."""
from itertools import combinations

import numpy as np

from .overlap import _array, _clip
from .field_store import _box_index


def _exterior(mesh):
    owners = {}
    for i,cell in enumerate(mesh["tetrahedra"]):
        for face in combinations(sorted(cell),3):
            owners[face] = i if face not in owners else None
    x = np.asarray(mesh["nodes_m"],float)
    result = {}
    for face,i in owners.items():
        if i is None:
            continue
        tip, = set(mesh["tetrahedra"][i])-set(face)
        tri = x[list(face)]
        n = np.cross(tri[1]-tri[0],tri[2]-tri[0])
        area = np.linalg.norm(n)/2
        if n @ (x[tip]-tri[0])>0:
            n = -n
        result[face] = (i,[mesh["cell_bodies"][i],mesh["cell_regions"][i]],tri,n/(2*area),area)
    return result


def trace(reference,rebuilt,surfaces,step):
    """Called on validated meshes. Require unchanged oriented material coverage."""
    if not isinstance(surfaces,dict) or not surfaces or surfaces.keys()-reference["faces"].keys():
        raise ValueError("select named reference surfaces")
    old,new = _exterior(reference),_exterior(rebuilt)
    keys = list(new)
    xyz = np.stack([r[2] for r in new.values()])
    candidates = _box_index(xyz.min(axis=1),xyz.max(axis=1))
    reports = {}
    replaced = set(step.get("replace_cells") or [])
    for name,pair in surfaces.items():
        if pair in (step.get("replace") or []):
            raise ValueError(f"replaced surface {name}")
        mapped = {}
        error = 0.
        for k,row in enumerate(reference["faces"][name]):
            _,label,tri,n,area = old[tuple(sorted(row))]
            if label!=pair:
                raise ValueError(f"wrong material on reference surface {name}")
            axis = np.argmax(abs(n))
            local = tri-tri[0]
            plane = np.delete(local,axis,axis=1)
            tol = 1e-10*np.max(abs(local))
            total = 0.
            for j in candidates(tri.min(axis=0)-tol,tri.max(axis=0)+tol):
                key = keys[j]
                i,tag,t,m,size = new[key]
                rel = t-tri[0]
                if (tag!=pair or n @ m<1-1e-10 or np.max(abs(rel @ n))>tol):
                    continue
                overlap = sum(a for a,_ in _clip(plane,np.delete(rel,axis,axis=1)))/abs(n[axis])
                if overlap<=1e-12*min(area,size):
                    continue
                if i in replaced:
                    raise ValueError(f"replaced surface {name}")
                total += overlap
                mapped.setdefault(key,{})[str(k)] = float(overlap)
            error = max(error,abs(total/area-1))
        for key,parents in mapped.items():
            error = max(error,abs(sum(parents.values())/new[key][4]-1))
        if not error<=1e-8:
            raise ValueError(f"missing, partial or ambiguous surface {name}")
        if name in rebuilt["faces"]:
            existing = {tuple(sorted(t)) for t in rebuilt["faces"][name]}
            if existing!=mapped.keys():
                raise ValueError(f"conflicting rebuilt label {name}")
        # Give the detector a consistent outward winding even after renumbering.
        triangles = []
        for key in mapped:
            _,_,t,n,_ = new[key]
            triangles.append(list(key if np.cross(t[1]-t[0],t[2]-t[0]) @ n>0 else key[::-1]))
        reports[name] = dict(pair=pair,triangles=triangles,parents_m2=list(mapped.values()),
            area_m2=float(sum(new[k][4] for k in mapped)),max_relative_error=float(error))
    return reports


def attach(mesh,report):
    faces = dict(mesh["faces"])
    faces.update({k:v["triangles"] for k,v in report.items()})
    return dict(mesh,faces=faces)


def compile_loads(mesh,surfaces,advance):
    """Use only named patches for all geometry-dependent follower arguments."""
    from .partition_contact import registration
    a = dict(advance)
    request = a.pop("surface_loads")
    if (not surfaces or set(request)-{"fixed","force_N","changes","layer_W","report_supports"} or
            {"fixed","loads_N","cell_power_W"} & a.keys()):
        raise ValueError("use tracked surfaces and no indexed loads with surface_loads")
    x = np.asarray(mesh["nodes_m"],float)
    def triangles(name):
        if name not in surfaces:
            raise ValueError(f"untracked load surface {name}")
        return np.array(mesh["faces"][name])
    def forces(values):
        force = np.zeros_like(x)
        for name,value in values.items():
            ids = triangles(name)
            p,q,r = x[ids].transpose(1,0,2)
            area = np.linalg.norm(np.cross(q-p,r-p),axis=1)
            load = _array(value,(3,),"force_N")
            np.add.at(force,ids,area[:,None,None]*load/(3*area.sum()))
        return force.tolist()
    def powers(values):
        exterior = _exterior(mesh)
        power = np.zeros(len(mesh["tetrahedra"]))
        for name,value in values.items():
            rows = [exterior[tuple(sorted(t))] for t in triangles(name)]
            area = np.array([r[4] for r in rows])
            np.add.at(power,[r[0] for r in rows],area*_array(value,(),"layer_W")/area.sum())
        return power.tolist()
    supports = {}
    for name,axes in request["fixed"].items():
        if (not isinstance(axes,str) or not axes or set(axes)-set("xyz")
                or len(set(axes))!=len(axes)):
            raise ValueError("give unique fixed axes from xyz")
        supports[name] = [3*i+"xyz".index(d) for i in np.unique(triangles(name)).tolist() for d in axes]
    a["fixed"] = sorted({d for group in supports.values() for d in group})
    a["loads_N"] = forces(request.get("force_N",{}))
    if "layer_W" in request:
        a["cell_power_W"] = powers(request["layer_W"])
    if a.get("follower") is not None:
        f = a["follower"] = dict(a["follower"])
        if ({"expected","identities","load_changes","supports"} & f.keys()
                or any(k not in surfaces or surfaces[k][0]!=body for body,k in f["skins"].items())):
            raise ValueError("use tracked follower skins without indexed registration")
        if request.get("report_supports"):
            f["supports"] = supports
        if request.get("changes"):
            f["load_changes"] = []
            for change in request["changes"]:
                if set(change)-{"time_s","force_N","layer_W"}:
                    raise ValueError("change surface maps at time_s")
                event = dict(time_s=change["time_s"])
                if "force_N" in change:
                    event["loads_N"] = forces(change["force_N"])
                if "layer_W" in change:
                    event["cell_power_W"] = powers(change["layer_W"])
                f["load_changes"].append(event)
        f["expected"] = registration(mesh,fixed=a["fixed"],skins=f["skins"],loads_N=a["loads_N"],
            cell_power_W=a.get("cell_power_W"),history_axes=f.get("history_axes"),load_changes=f.get("load_changes"))
    elif "changes" in request or request.get("report_supports"):
        raise ValueError("surface load changes require a follower")
    return a


def bindings(surfaces,observations,indices):
    """Prepare consecutive archive_monitor input for named material traces."""
    faces = [[body,material,name] for name,(body,material) in surfaces.items()]
    return dict(bindings=[dict(index=i,faces=faces,observations=observations) for i in indices])
