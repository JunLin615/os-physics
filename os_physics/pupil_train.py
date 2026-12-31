"""One-way unfolded propagation with absorbed heat returned to each solid."""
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
            origin_m, u, v, ray_clearance_m, absorptance):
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
    rays = []
    for j,i in np.ndindex(incident.shape):
        point = origin_m+np.array([i,j])*pitch@np.asarray([u,v])
        rays.append(dict(origin=(1000*(point+ray_clearance_m*axis)).tolist(),direction=(-axis).tolist()))
    found = query(meshes,index,rays,1,lambda:None)
    hits = [r["hits"][0] for r in found if r["hits"]]
    if len(hits)!=incident.size:
        raise ValueError(f"pupil coverage {len(hits)}/{incident.size} sample centres")
    grid = np.asarray(hits,dtype=object).reshape(incident.shape).tolist()
    registration = dict(plane=plane,origin_m=origin_m,u=u,v=v,projected=True)
    cold = export.residual_aperture(record,grid,**registration)
    fraction = np.broadcast_to(np.asarray(absorptance,float),incident.shape)
    if not np.all((0<=fraction)&(fraction<=1)):
        raise ValueError("give a passive absorptance per projected sample")
    loads,power = _deposit(base["selection"]["observation"],mesh,hits,incident*fraction)
    model["thermal"] = dict(thermal,fluxes=[*thermal.get("fluxes",[]),*loads])
    result = instrument.heated_facets(packet,pick,**model)
    hot = export.render_registered(packet,source=source,magnification=0,**result["selection"])
    screen = export.residual_aperture(hot,grid,**registration)
    outgoing = screen["plane"]
    for key in ("ex","ey"):
        outgoing[key] = (np.asarray(outgoing[key])*np.sqrt(1-fraction)[...,None]).tolist()
    extra = result["thermal"]["input_W"]-base["thermal"]["input_W"]
    audit = dict(samples=len(hits),sample_area_m2=float(pitch.prod()),
                 incident_W=float(incident.sum()),absorbed_W=float(power.sum()),
                 thermal_increment_W=extra,thermal_mapping_error_W=float(extra-power.sum()),
                 triangle_W=power.tolist(),reflected_W=float((incident*(1-fraction)).sum()),
                 mapping_error_W=float(power.sum()-(incident*fraction).sum()),
                 cold_phase_rad=cold["phase_rad"],cold_temperature_K=cold["temperature_K"])
    return dict(solution=result,screen=screen,audit=audit)


def solve(*, packet, source, plane, origin_nm, first, following):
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
            wave = propagate(source=source,plane=plane,origin_nm=origin_nm,**item["gap"])
            plane,origin_nm = wave["plane"],wave["origin_nm"]
            flux = np.asarray(wave["flux_z_W_m2"])
        if flux.ndim!=2 or not np.all((flux>=0)&np.isfinite(flux)):
            raise ValueError("require forward finite flux at every pupil sample")
        instance = station["pick"]["instance"]
        if instance in seen:
            raise ValueError("use thermally independent instances")
        seen.add(instance)
        incident = flux*(plane["dx_nm"]*plane["dy_nm"]*1e-18)
        point = _screen(packet,source,plane,incident,**station)
        if wave is not None:
            point.update(propagation=wave)
            point["audit"]["gap_difference_W"] = float(stations[-1]["audit"]["reflected_W"]-incident.sum())
        stations.append(point)
        plane = point["screen"]["plane"]
    return dict(source=source,stations=stations,plane=plane,origin_nm=origin_nm)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    print(json.dumps(solve(**project.loads(parser.parse_args().job.read_text())),allow_nan=False))
