"""Rebind persistent external material patches by bidirectional overlap."""
from itertools import combinations

import numpy as np

from .overlap import _array, _clip
from ._partition_facets import accepts, follow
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


def trace(reference,rebuilt,surfaces,step,retreat=None):
    """Use generated cut ancestry or bidirectional overlap on an explicit rebuild."""
    if not isinstance(surfaces,dict) or not surfaces or surfaces.keys()-reference["faces"].keys():
        raise ValueError("select named reference surfaces")
    old,new = _exterior(reference),_exterior(rebuilt)
    if retreat is not None:
        return follow(reference,rebuilt,surfaces,retreat,old,new,step.get("radial_origins_m"))
    keys = list(new)
    xyz = np.stack([r[2] for r in new.values()])
    candidates = _box_index(xyz.min(axis=1),xyz.max(axis=1))
    reports = {}
    replaced = set(step.get("replace_cells") or [])
    for name,pair in surfaces.items():
        if any(accepts(pair,p) for p in step.get("replace") or []):
            raise ValueError(f"replaced surface {name}")
        mapped = {}
        error = 0.
        for k,row in enumerate(reference["faces"][name]):
            _,label,tri,n,area = old[tuple(sorted(row))]
            if not accepts(pair,label):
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
                if (tag!=label or n @ m<1-1e-10 or np.max(abs(rel @ n))>tol):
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
    mechanical = {"force_N","traction_Pa","pressure_Pa"}
    thermal = {"layer_W","layer_flux_W_m2"}
    if (not surfaces or set(request)-mechanical-thermal-{"fixed","changes","report_supports"} or
            {"fixed","loads_N","cell_power_W"} & a.keys()):
        raise ValueError("use tracked surfaces and no indexed loads with surface_loads")
    x = np.asarray(mesh["nodes_m"],float)
    def triangles(name):
        if name not in surfaces:
            raise ValueError(f"untracked load surface {name}")
        return np.array(mesh["faces"][name])
    exterior = _exterior(mesh)
    def forces(values):
        force = np.zeros_like(x)
        for name,value in values.get("force_N",{}).items():
            ids = triangles(name)
            p,q,r = x[ids].transpose(1,0,2)
            area = np.linalg.norm(np.cross(q-p,r-p),axis=1)
            load = _array(value,(3,),"force_N")
            np.add.at(force,ids,area[:,None,None]*load/(3*area.sum()))
        for channel in ("pressure_Pa","traction_Pa"):
            for name,value in values.get(channel,{}).items():
                ids = triangles(name)
                rows = [exterior[tuple(sorted(t))] for t in ids]
                area = np.array([r[4] for r in rows])
                if channel=="pressure_Pa":
                    traction = -np.array([r[3] for r in rows])*_array(value,(),channel)
                    traction = np.repeat(traction[:,None,:],3,axis=1)
                else:
                    # t(x) = t0 + G(x-o) in material coordinates.
                    if set(value)!={"origin_m","value_Pa","gradient_Pa_m"}:
                        raise ValueError("supply an affine traction field")
                    dx = x[ids]-_array(value["origin_m"],(3,),"origin")
                    gradient = _array(value["gradient_Pa_m"],(3,3),"gradient")
                    traction = dx @ gradient.T+_array(value["value_Pa"],(3,),channel)
                local = (traction+traction.sum(axis=1,keepdims=True))*area[:,None,None]/12
                np.add.at(force,ids,local)
        return force.tolist()
    def powers(values):
        power = np.zeros(len(mesh["tetrahedra"]))
        for name,value in values.get("layer_W",{}).items():
            rows = [exterior[tuple(sorted(t))] for t in triangles(name)]
            area = np.array([r[4] for r in rows])
            np.add.at(power,[r[0] for r in rows],area*_array(value,(),"layer_W")/area.sum())
        for name,value in values.get("layer_flux_W_m2",{}).items():
            flux = _array(value,(),"flux")
            for tri in triangles(name):
                cell,_,_,_,area = exterior[tuple(sorted(tri))]
                power[cell] += area*flux
        return power.tolist()
    supports = {}
    for name,axes in request["fixed"].items():
        if (not isinstance(axes,str) or not axes or set(axes)-set("xyz")
                or len(set(axes))!=len(axes)):
            raise ValueError("give unique fixed axes from xyz")
        supports[name] = [3*i+"xyz".index(d) for i in np.unique(triangles(name)).tolist() for d in axes]
    a["fixed"] = sorted({d for group in supports.values() for d in group})
    a["loads_N"] = forces(request)
    if thermal & request.keys():
        a["cell_power_W"] = powers(request)
    if a.get("follower") is not None:
        f = a["follower"] = dict(a["follower"])
        if ({"expected","identities","load_changes","supports"} & f.keys()
                or any(k not in surfaces or surfaces[k][0]!=body for body,k in f["skins"].items())):
            raise ValueError("use tracked follower skins without indexed registration")
        if request.get("report_supports"):
            f["supports"] = supports
        if request.get("changes"):
            f["load_changes"] = []
            held = request.copy()
            for change in request["changes"]:
                if set(change)-mechanical-thermal-{"time_s"}:
                    raise ValueError("change surface maps at time_s")
                event = dict(time_s=change["time_s"])
                held.update(change)
                if mechanical & change.keys():
                    event["loads_N"] = forces(held)
                if thermal & change.keys():
                    event["cell_power_W"] = powers(held)
                f["load_changes"].append(event)
        f["expected"] = registration(mesh,fixed=a["fixed"],skins=f["skins"],loads_N=a["loads_N"],
            cell_power_W=a.get("cell_power_W"),history_axes=f.get("history_axes"),load_changes=f.get("load_changes"))
    elif "changes" in request or request.get("report_supports"):
        raise ValueError("surface load changes require a follower")
    return a


def bindings(surfaces,observations,indices):
    """Prepare consecutive archive_monitor input for named material traces."""
    if any(isinstance(m,list) for _,m in surfaces.values()):
        raise ValueError("select single material patches for planar detector bindings")
    faces = [[body,material,name] for name,(body,material) in surfaces.items()]
    return dict(bindings=[dict(index=i,faces=faces,observations=observations) for i in indices])
