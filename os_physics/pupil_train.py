"""Unfolded propagation with absorbed heat returned to each solid."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import export, instrument, project


def _deposit(observation, mesh, hits, watts):
    """Render and the welded trace retain the same CAD face triangle order."""
    ids = np.asarray(observation["nodes"])[observation["triangles"]]
    points = np.asarray(mesh["nodes_m"])
    energy = np.zeros(len(ids))
    np.add.at(energy,[h["triangle"] for h in hits],watts.ravel())
    loads = []
    for i in np.flatnonzero(energy):
        a,b,c = points[ids[i]]
        area = np.linalg.norm(np.cross(b-a,c-a))/2
        loads.append(dict(faces=[ids[i].tolist()],inward_W_m2=float(energy[i]/area)))
    return loads,energy


def _screen(packet, source, plane, incident, *, pick, mesh, mechanical, thermal,
            origin_m, u, v, ray_clearance_m, absorptance, finite=False, thermal_rounds=0,
            opaque_instances=(), blockers_m=(), coherent_cells=False, retain_modes=False, shared=None, visit=0, _opposite=None):
    from os_render.scene import compile_scene
    from os_render.spatial import prepare, query

    if "times_s" in thermal or "loads" in thermal or not 0<ray_clearance_m<np.inf:
        raise ValueError("use steady thermal data and finite positive ray clearance")
    model = dict(mesh=mesh,mechanical=mechanical,thermal=thermal)
    base = instrument.heated_facets(packet,pick,**model)
    record = export.render_registered(packet,source=source,magnification=0,**base["selection"])
    meshes = compile_scene(record["scene"],{})
    index,_ = prepare(None,meshes,{},lambda:None)
    axis = np.cross(u,v)
    pitch = np.array([plane["dx_nm"],plane["dy_nm"]])*1e-9
    def trace(points):
        rays = [dict(origin=(1000*(point+ray_clearance_m*axis)).tolist(),direction=(-axis).tolist())
                for point in points]
        found = query(meshes,index,rays,1,lambda:None) if rays else []
        hits = [r["hits"][0] for r in found if r["hits"]]
        if len(hits)!=len(rays):
            raise ValueError(f"pupil coverage {len(hits)}/{len(rays)} samples")
        return hits

    if retain_modes and not coherent_cells:
        raise ValueError("retained modes require coherent cells")
    if coherent_cells and not finite:
        raise ValueError("coherent cells require finite footprints")
    if not coherent_cells:
        hits = trace([origin_m+np.array([i,j])*pitch@np.asarray([u,v])
                      for j,i in np.ndindex(incident.shape)])
        grid = np.asarray(hits,dtype=object).reshape(incident.shape).tolist()
        registration = dict(plane=plane,origin_m=origin_m,u=u,v=v,projected=True)
        cold = export.residual_aperture(record,grid,**registration)
    fraction = np.broadcast_to(np.asarray(absorptance,float),incident.shape)
    if not np.all((0<=fraction)&(fraction<=1)):
        raise ValueError("give a passive absorptance per projected sample")
    obs = base["selection"]["observation"]
    absorbed = incident*fraction
    coverage = np.ones_like(incident)
    fields = thermal
    if finite:
        from . import pupil_heat
        faces = np.asarray(obs["nodes"])[obs["triangles"]]
        blockers = list(blockers_m)
        for name in opaque_instances:
            item, = [obj for obj in packet["instances"] if obj["id"]==name]
            blockers.extend(np.asarray(item["vertices_mm"])[item["triangles"]]/1000)
        args = (origin_m,[u,v],pitch,absorbed,ray_clearance_m,blockers)
        probes = [] if coherent_cells else None
        # Mark by area even on a dark pass, keeping all feedback meshes identical.
        _,lit,areas = pupil_heat.deposit(mesh["nodes_m"],faces,origin_m,[u,v],pitch,
                                    np.ones_like(incident),ray_clearance_m,blockers,probes=probes)
        if coherent_cells:
            triangles = np.asarray(mesh["nodes_m"])[faces]
            points = [row[:3]@triangles[i] for _,_,i,row in probes]
            # Launch on the same plane as the depth clipping operation.
            hits = trace([p+axis*((origin_m-p)@axis) for p in points])
            cold = pupil_heat.coherent(record,plane,probes,hits,[u,v],incident.shape)
        if thermal_rounds and _opposite is not None:
            # Mark the geometric union, including beams that are currently dark.
            opposite = list(_opposite)+blockers[len(blockers_m):]
            _,other_lit,_ = pupil_heat.deposit(mesh["nodes_m"],faces,origin_m,[u,v],pitch,
                np.ones_like(incident),ray_clearance_m,opposite)
            lit = np.maximum(lit, other_lit)
        grid_mesh,fields,parents,skin = pupil_heat.refine(mesh,thermal,faces,
            set(np.flatnonzero(lit)),thermal_rounds)
        fine_probes = []
        skin_faces = [f for _,f in skin]
        loads,children,coverage = pupil_heat.deposit(grid_mesh["nodes_m"],skin_faces,*args,
                                                   probes=fine_probes)
        if np.max(abs(coverage-areas))>1e-8 or np.max(coverage)>1+1e-8:
            raise ValueError("unresolved projected coverage")
        power = np.bincount([i for i,_ in skin],children,minlength=len(faces))
        model["thermal_split"] = grid_mesh,parents
    else:
        if thermal_rounds or opaque_instances or len(blockers_m):
            raise ValueError("finite cells required for bisection or obstruction")
        loads,power = _deposit(obs,mesh,hits,absorbed)
    applied = loads
    if shared is not None:
        old,new = shared
        new[visit] = (loads,absorbed*coverage)
        applied = [load for i,(part,_) in old.items() if i!=visit for load in part]+loads
    model["thermal"] = dict(fields,fluxes=[*fields.get("fluxes",[]),*applied])
    result = instrument.heated_facets(packet,pick,**model)
    hot = export.render_registered(packet,source=source,magnification=0,**result["selection"])
    if coherent_cells:
        modes = {} if retain_modes else None
        screen = pupil_heat.coherent(hot,plane,probes,hits,[u,v],incident.shape,modes=modes)
        if retain_modes:
            screen["cell_modes"] = []
            for (y,x),rows in modes.items():
                weights = [w for w,_,_,_ in rows]
                weights.append(max(0.,1-sum(weights)))
                phasors = np.array([z for _,z,_,_ in rows]+[0j])
                field = np.array([complex(*plane[k][y][x]) for k in ("ex","ey")])
                samples = np.outer(phasors*np.sqrt(weights),field*np.sqrt(1-fraction[y,x]))
                coefficients = pupil_heat.change_basis(samples,weights)
                screen["cell_modes"].append(dict(pixel=[y,x],weights=weights,
                    facets=[[i,b] for _,_,i,b in rows],
                    offset_nm=[((b@triangles[i]-origin_m)@np.asarray([u,v]).T*1e9).tolist()
                               for _,_,i,b in rows],
                    xy=np.stack([coefficients.real,coefficients.imag],axis=-1).tolist()))
    else:
        screen = export.residual_aperture(hot,grid,**registration)
    if finite:
        screen["visible_mean_P2_K"] = pupil_heat.mean_temperature(
            result["thermal"],skin_faces,fine_probes,incident.shape)
    outgoing = screen["plane"]
    scale = 1-fraction if coherent_cells else (1-fraction)*coverage
    for key in ("ex","ey"):
        outgoing[key] = (np.asarray(outgoing[key])*np.sqrt(scale)[...,None]).tolist()
    extra = result["thermal"]["input_W"]-base["thermal"]["input_W"]
    other = sum(float(a.sum()) for i,(_,a) in shared[0].items() if i!=visit) if shared else 0.
    audit = dict(coverage=coverage.tolist(),unreturned_W=float((incident*(1-coverage)).sum()),
                 other_visits_W=other,samples=len(hits),sample_area_m2=float(pitch.prod()),
                 incident_W=float(incident.sum()),absorbed_W=float(power.sum()),
                 thermal_increment_W=extra,thermal_mapping_error_W=float(extra-power.sum()-other),
                 triangle_W=power.tolist(),reflected_W=float((incident*(1-fraction)*coverage).sum()),
                 mapping_error_W=float(power.sum()-(absorbed*coverage).sum()),
                 cold_phase_rad=cold["phase_rad"],cold_temperature_K=cold["temperature_K"])
    if coherent_cells:
        audit["resolved_W"] = float((incident*scale*screen["mode_fraction"]).sum())
        audit["unresolved_W"] = audit["reflected_W"]-audit["resolved_W"]
    return dict(solution=result,screen=screen,audit=audit)



def modal_gap(screen, *, source, origin_nm, target_origin_nm, shape, dx_nm, dy_nm, gap_nm):
    """Reconstruct clipped quadrature sources and sum vector fields before flux."""
    from os_photonics.finite_aperture import solve
    from .pupil_heat import change_basis

    if "cell_modes" not in screen:
        raise ValueError("modal gap needs retained coherent cells")
    plane = screen["plane"]
    field = np.zeros((*shape,6),complex)
    def unpack(pairs):
        a = np.asarray(pairs,float)
        return a[...,0]+1j*a[...,1]
    def pack(a):
        return np.stack([a.real,a.imag],axis=-1).tolist()

    count = 0
    for cell in screen["cell_modes"]:
        weights = cell["weights"]
        samples = change_basis(unpack(cell["xy"]),weights)
        # Last slot is the masked part of the cell. Each sample already
        # carries sqrt(area fraction), so apply just the other square root.
        for offset,w,xy in zip(cell["offset_nm"],weights[:-1],samples[:-1],strict=True):
            ex,ey = xy*np.sqrt(w)
            if not (ex or ey):
                continue
            point = dict(plane,ex=[[pack(ex)]],ey=[[pack(ey)]])
            wave = solve(source=source,plane=point,origin_nm=np.add(origin_nm,offset).tolist(),
                         target_origin_nm=target_origin_nm,shape=shape,dx_nm=dx_nm,dy_nm=dy_nm,
                         gap_nm=gap_nm,subcells=1)
            values = [wave["plane"]["ex"],wave["plane"]["ey"],wave["ez_V_m"],
                      *[wave["H_A_m"][k] for k in "xyz"]]
            field += np.stack([unpack(v) for v in values],axis=-1)
            count += 1
    if not count:
        raise ValueError("no illuminated quadrature sources")
    ex,ey,ez,hx,hy,hz = np.moveaxis(field,-1,0)
    flux = .5*(ex*hy.conj()-ey*hx.conj()).real
    return dict(source=source,method="coherent_facet_quadrature",origin_nm=target_origin_nm,
                output_z_nm=gap_nm,diagnostics=dict(emitters=count),
                plane=dict(ex=pack(ex),ey=pack(ey),dx_nm=dx_nm,dy_nm=dy_nm,
                           wavelength_nm=plane["wavelength_nm"],field_unit_v_m=1),
                ez_V_m=pack(ez),H_A_m=dict(x=pack(hx),y=pack(hy),z=pack(hz)),
                flux_z_W_m2=flux.tolist())

def _pass(*, packet, source, plane, origin_nm, first, following, shared):
    """Reflect calibrated full cells, propagating tangential fields between stations."""
    from os_photonics.finite_aperture import solve as propagate

    if set(plane)-{"ex","ey","field_unit_v_m","dx_nm","dy_nm","wavelength_nm","n"}:
        raise ValueError("give full vector cells in vacuum")
    unit = plane["field_unit_v_m"]
    if not 0<unit<np.inf:
        raise ValueError("give a finite positive electric field unit")
    flux = sum(np.sum(np.square(np.asarray(plane[k],float)),axis=-1)
               for k in ("ex","ey"))*unit**2/(2*376.730313)
    stations = []
    seen = set()
    for item in [None,*following]:
        wave = None
        station = first
        if item is not None:
            station = item["station"]
            if "modal_gap" in item:
                if "gap" in item:
                    raise ValueError("choose one propagation method")
                wave = modal_gap(stations[-1]["screen"],source=source,origin_nm=origin_nm,
                                 **item["modal_gap"])
            else:
                wave = propagate(source=source,plane=plane,origin_nm=origin_nm,**item["gap"])
            plane,origin_nm = wave["plane"],wave["origin_nm"]
            flux = np.asarray(wave["flux_z_W_m2"])
        if flux.ndim!=2 or not np.all((flux>=0)&np.isfinite(flux)):
            raise ValueError("require forward finite flux at every pupil sample")
        instance = station["pick"]["instance"]
        if instance in seen and shared is None:
            raise ValueError("use thermally independent instances")
        seen.add(instance)
        incident = flux*(plane["dx_nm"]*plane["dy_nm"]*1e-18)
        point = _screen(packet,source,plane,incident,**station,visit=len(stations),
                        shared=None if shared is None else shared[instance])
        if wave is not None:
            point.update(propagation=wave)
            audit = stations[-1]["audit"]
            sent = audit["reflected_W"] if "modal_gap" in item else audit.get("resolved_W",audit["reflected_W"])
            point["audit"]["gap_difference_W"] = float(sent-incident.sum())
        stations.append(point)
        plane = point["screen"]["plane"]
    return dict(source=source,stations=stations,plane=plane,origin_nm=origin_nm)


def solve(*, packet, source, plane, origin_nm, first, following, feedback=None):
    """Iterate steady heating across a finite prescribed sequence of reflections."""
    job = dict(packet=packet,source=source,plane=plane,origin_nm=origin_nm,
               first=first,following=following)
    if feedback is None:
        return _pass(**job,shared=None)
    limit,tol = feedback["iterations"],feedback["tolerance_W"]
    if type(limit)!=int or limit<2 or not 0<tol<np.inf:
        raise ValueError("supply at least two iterations and positive finite watt tolerance")
    models = {}
    for station in [first,*[r["station"] for r in following]]:
        key = station["pick"]["instance"]
        if models.setdefault(key,station)!=station:
            raise ValueError("repeat identical station data on each return")
    previous = {k:{} for k in models}
    errors = []
    for _ in range(limit):
        shared = {k:(previous[k],{}) for k in models}
        result = _pass(**job,shared=shared)
        if errors or any(previous.values()):
            errors.append(sum(float(abs(a-old[i][1]).sum())
                              for old,new in shared.values() for i,(_,a) in new.items()))
            if errors[-1]<=tol:
                break
        previous = {k:new for k,(_,new) in shared.items()}
    result["feedback"] = dict(converged=errors[-1]<=tol,changes_W=errors)
    return result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    print(json.dumps(solve(**project.loads(parser.parse_args().job.read_text())),allow_nan=False))
