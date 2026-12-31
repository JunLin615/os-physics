"""Nonsequential, power-normalized Jones rays on registered instrument faces."""
import argparse
from collections import defaultdict, deque
import json
from pathlib import Path

import numpy as np

from . import export, instrument, project


def _vector(x):
    v = np.asarray(x,float)
    if v.shape!=(3,) or not np.isfinite(v).all():
        raise ValueError("give a finite Cartesian vector")
    return v


def _unit(x):
    v = _vector(x)
    size = np.linalg.norm(v)
    if not 0<size<np.inf:
        raise ValueError("need nonzero finite axis")
    return v/size


def _complex(pairs,shape):
    v = np.asarray(pairs,float)
    if v.shape!=(*shape,2) or not np.isfinite(v).all():
        raise ValueError("check complex component pairs")
    return v[...,0]+1j*v[...,1]


def _pairs(v):
    return np.stack([v.real,v.imag],axis=-1).tolist()


def _power(v):
    return float(np.vdot(v,v).real)


def _ports(model):
    matrix = _complex(model,(4,2))
    if np.linalg.norm(matrix,2)>1+1e-12:
        raise ValueError("passive Jones scattering required for all polarizations")
    return matrix


def _scatter(direction, field, normal, matrix):
    # s is shared by both output frames. At normal incidence use a
    # deterministic tangent for anisotropic coatings on either side.
    s = np.cross(direction,normal)
    if np.linalg.norm(s)<1e-12:
        s = np.cross(direction,np.eye(3)[np.argmin(abs(direction))])
    s = _unit(s)
    incoming = [s@field,np.cross(direction,s)@field]
    reflected = _unit(direction-2*(direction@normal)*normal)
    for mode,d,pair in zip(("R","T"),(reflected,direction),(matrix@incoming).reshape(2,2)):
        yield mode,d,pair[0]*s+pair[1]*np.cross(d,s)


def solve(*,packet,source,stations,rays,wavelength_m,max_hits,ray_budget,clearance_m):
    """Thin two-sided sheets in vacuum. Deposit incoherent powers on P2 solids."""
    from os_render.scene import compile_scene
    from os_render.spatial import prepare,query

    if (not 0<wavelength_m<np.inf or not 0<clearance_m<np.inf or
            any(type(v)!=int or v<1 for v in (max_hits,ray_budget)) or not rays or len(rays)>ray_budget):
        raise ValueError("check wavelength, clearance and positive path budgets")
    bases = []
    matrices = []
    seen = set()
    for station in stations:
        key = station["pick"]["instance"]
        if key in seen or "times_s" in station["thermal"] or "loads" in station["thermal"]:
            raise ValueError("use one steady selected face per independent instance")
        seen.add(key)
        matrices.append(_ports(station["jones"]))
        bases.append(instrument.heated_facets(packet,**{k:station[k] for k in
                                                        ("pick","mesh","mechanical","thermal")}))
    record = export.render_assembly(packet,[b["selection"] for b in bases],source=source,magnification=0)
    meshes = compile_scene(record["scene"],{})
    index,_ = prepare(None,meshes,{},lambda:None)
    objects = {o["id"]:i for i,o in enumerate(record["scene"]["objects"])}
    pending = deque()
    launched = 0.
    for i,ray in enumerate(rays):
        d = _unit(ray["direction"])
        e = _complex(ray["field_sqrt_W"],(3,))
        if not 0<_power(e)<np.inf or abs(d@e)>1e-12*np.linalg.norm(e):
            raise ValueError("use nonzero transverse power amplitudes")
        pending.append((str(i),_vector(ray["origin_m"]),d,e,0))
        launched += _power(e)
    visits = []
    leaves = []
    loads = [defaultdict(list) for _ in stations]
    escaped = truncated = absorbed = 0.
    used = 0
    while pending:
        path,x,d,e,depth = pending.popleft()
        power = _power(e)
        limited = depth>=max_hits or used>=ray_budget
        if not limited:
            used += 1
            start = x+clearance_m*d if depth else x
            request = dict(origin=(start*1000).tolist(),direction=d.tolist())
            hits = query(meshes,index,[request],1,lambda:None)[0]["hits"]
        if limited or not hits:
            leaves.append(dict(path=path,origin_m=x.tolist(),direction=d.tolist(),
                               field_sqrt_W=_pairs(e),power_W=power,limited=limited))
            if limited:
                truncated += power
            else:
                escaped += power
            continue
        hit = hits[0]
        i = objects[hit["id"]]
        triangle = hit["triangle"]
        point = np.asarray(hit["mesh_point_mm"])*.001
        distance = float((point-x)@d)
        if distance<=0:
            raise ValueError("launch away from a surface")
        field = e*np.exp(2j*np.pi*(distance%wavelength_m)/wavelength_m)
        branches = list(_scatter(d,field,_unit(hit["normal"]),matrices[i]))
        heat = max(0.,power-sum(_power(v) for _,_,v in branches))
        absorbed += heat
        if heat:
            loads[i][triangle].append([*hit["weights"],heat])
        visits.append(dict(path=path,instance=stations[i]["pick"]["instance"],
                           triangle=triangle,point_m=point.tolist(),distance_m=distance,
                           incident_W=power,absorbed_W=heat,
                           outgoing_W={k:_power(v) for k,_,v in branches}))
        for mode,axis,v in branches:
            if _power(v)>0:
                pending.append((path+mode,point,axis,v,depth+1))

    solutions = {}
    for station,base,samples in zip(stations,bases,loads):
        obs = base["selection"]["observation"]
        faces = np.asarray(obs["nodes"])[obs["triangles"]]
        flux = [dict(faces=[faces[i].tolist()],samples_W=rows) for i,rows in samples.items()]
        thermal = station["thermal"]
        hot = instrument.heated_facets(packet,station["pick"],mesh=station["mesh"],
            mechanical=station["mechanical"],thermal=dict(thermal,fluxes=[*thermal.get("fluxes",[]),*flux]))
        extra = hot["thermal"]["input_W"]-base["thermal"]["input_W"]
        hot["mapping_error_W"] = extra-sum(r[3] for rows in samples.values() for r in rows)
        solutions[station["pick"]["instance"]] = hot
    return dict(source=source,visits=visits,leaves=leaves,solutions=solutions,
                launched_W=launched,absorbed_W=absorbed,escaped_W=escaped,truncated_W=truncated,
                balance_W=launched-absorbed-escaped-truncated,queries=used)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    print(json.dumps(solve(**project.loads(parser.parse_args().job.read_text())),allow_nan=False))
