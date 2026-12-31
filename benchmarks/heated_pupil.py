"""Synthetic heated Mech drums with an ideal pupil relay between reflections."""
import json

import numpy as np
from os_render.scene import compile_scene
from os_render.spatial import prepare, query
from os_photonics.finite_aperture import solve
from os_physics import export, instrument, port_cameras
from curved_return import scene
from port_cameras import build


def drum(packet, item, pick, flux, *, inputs=False):
    # Star fan for these convex drums only. Weld CAD seams before meshing.
    xyz,idx = np.unique(np.round(np.array(item["vertices_mm"])/1000,14),
                        axis=0,return_inverse=True)
    faces = idx.ravel()[item["triangles"]]
    top = faces[(xyz[faces,2]==.006).all(axis=1)]
    bottom = faces[(xyz[faces,2]==0).all(axis=1)]
    nodes = np.vstack((xyz,xyz.mean(axis=0)))
    mesh = dict(nodes_m=nodes.tolist(),material_ids=[0]*len(faces),
                tetrahedra=np.column_stack((np.full(len(faces),len(xyz)),faces)).tolist())
    thermal = dict(reference_K=300,conductivity_W_mK=[12.],
                   fluxes=[dict(faces=top.tolist(),inward_W_m2=flux)],
                   baths=[dict(faces=bottom.tolist(),bath_K=300,h_W_m2K=1000.)])
    mechanical = dict(frame="bench",fixed=[3*int(i)+k for i in np.unique(bottom) for k in range(3)],
                      materials=[dict(E_Pa=70e9,nu=.22,alpha_per_K=8e-6)])
    if inputs:
        return dict(pick=pick,mesh=mesh,thermal=thermal,mechanical=mechanical)
    return instrument.heated_facets(packet,pick,mesh=mesh,thermal=thermal,mechanical=mechanical)


def check():
    packet,picks = scene(picks_only=True)
    flux = [1000.,2000.]
    solves = [drum(packet,item,p["pick"],f) for item,p,f in
              zip(packet["instances"],picks,flux)]
    selections = [r["selection"] for r in solves]
    record = export.render_assembly(packet,selections,source="synthetic thermal gradient",magnification=0)
    meshes = compile_scene(record["scene"],{})
    index,_ = prepare(None,meshes,{},lambda:None)
    plane = dict(ex=[[[1,0]]*2]*2,ey=[[[0,1]]*2]*2,field_unit_v_m=1e7,
                 wavelength_nm=500,dx_nm=1000,dy_nm=1000)
    screens = []
    u,v = np.array([0,1.,0]),np.array([0,0,1.])
    for obj,r,q in zip(record["scene"]["objects"],solves,flux):
        # Straddle a cylinder ridge. Keep rays close enough to avoid the other drum.
        xyz = np.array(record["fields"][obj["id"]]["points_m"])
        origin = np.array([xyz[:,0].max(),-.5e-6,.003-.5e-6])
        rays = [dict(origin=(1000*origin+.001*(i*u+j*v)+[1,0,0]).tolist(),
                     direction=[-1,0,0]) for j,i in np.ndindex(2,2)]
        hits = [q["hits"][0] for q in query(meshes,index,rays,1,lambda:None)]
        assert all(h["id"]==obj["id"] for h in hits)
        screen = export.residual_aperture(record,[hits[:2],hits[2:]],plane=plane,
                                         origin_m=origin,u=u,v=v,projected=True)
        assert screen["triangle_count"]>=2
        plane = screen["plane"]
        heat = r["thermal"]
        np.testing.assert_allclose(screen["temperature_K"],
            300+q*(.001+(.003+np.array([[-.5e-6],[.5e-6]]))/12)*np.ones((2,2)),atol=1e-10,rtol=0)
        screens.append(dict(screen,imbalance_W=heat["history"][-1]["imbalance_W"],
                            residual_N=r["solid"]["residual_N"]))
    job = build(4)
    job["case"]["optics"]["packet"] = solve(source="two relayed drums",plane=plane,
        origin_nm=[-500,-500],target_origin_nm=[-700,-700],shape=[8,8],
        dx_nm=200,dy_nm=200,gap_nm=100000,subcells=10)
    result = port_cameras.solve(**job)
    return dict(screens=screens,step=result["thermal"]["steps"][-1],
                transmitted_W=result["cameras"]["transmitted"]["response"]["totals"]["power_on_pixels_W"])


if __name__=="__main__":
    print(json.dumps(check(),allow_nan=False))
