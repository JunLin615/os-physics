"""Two Mech instances and a local Render phase screen feeding a hot optical stack."""
import json

import numpy as np
from os_mech import Assembly
from os_mech.observation import observe, pick
from os_photonics.finite_aperture import solve
from os_render.scene import compile_scene
from os_render.spatial import prepare, query

from os_physics import export, instrument, port_cameras, transfer
from port_cameras import build


def scene(*, picks_only=False):
    design = dict(schema="os-mech/design/1",units="mm",result="drum",features=[
        dict(id="drum",op="cylinder",origin=[0,0,0],radius=10,height=6)])
    assembly = Assembly(dict(schema="os-mech/assembly/1",units="mm",parts=dict(unit=design),
        instances=[dict(id="fixed",part="unit"),dict(id="slide",part="unit",parent="fixed",
        joint=dict(type="prismatic",axis=[1,0,0],limits=[21,40],value=24))]))
    packet = observe(assembly,deflection_mm=.03,angle_deg=15)
    selections = []
    for i,item in enumerate(packet["instances"]):
        face = next(f for f in item["faces"] if f["type"]=="cylinder")
        p = pick(assembly,packet,instance=item["id"],triangle=face["first_triangle"],weights=[1/3]*3)
        if picks_only:
            selections.append(dict(pick=p))
            continue
        obs = instrument.facets(packet,p,"bench")
        x = np.array(obs["points_m"])
        d = np.zeros_like(x)
        d[:,0] = 2e-6+(i+1)*1e-6*(x[:,2]/.006-.5)
        obs["history"] = [dict(time_s=0.,displacement_m=d.tolist(),**transfer._pose(x,d))]
        selections.append(dict(pick=p,observation=obs,index=0))
    return packet,selections


def sample(packet,selections,scale):
    record = export.render_assembly(packet,selections,source="synthetic shear",magnification=scale)
    meshes = compile_scene(record["scene"],{})
    index,_ = prepare(None,meshes,{},lambda:None)
    outputs = []
    for obj in record["scene"]["objects"]:
        ids = obj["triangles"][0]
        a,b,c = np.array(record["fields"][obj["id"]]["points_m"])[ids]
        u = (b-a)/np.linalg.norm(b-a)
        n = np.cross(u,c-a)
        n /= np.linalg.norm(n)
        v = np.cross(n,u)
        origin = (a+b+c)/3-(u+v)*.5e-6
        rays = []
        for j,i in np.ndindex(2,2):
            point = origin+1e-6*(i*u+j*v)
            r,s = np.linalg.lstsq(np.array([b-a,c-a]).T,point-a,rcond=None)[0]
            target = [1-r-s,r,s]@np.array(obj["vertices"])[ids]
            rays.append(dict(origin=(target+n).tolist(),direction=(-n).tolist()))
        hits = [q["hits"][0] for q in query(meshes,index,rays,1,lambda:None)]
        assert all(h["id"]==obj["id"] and h["triangle"]==0 for h in hits)
        plane = dict(ex=[[[1,0]]*2]*2,ey=[[[0,1]]*2]*2,field_unit_v_m=1e7,
                     wavelength_nm=500,dx_nm=1000,dy_nm=1000)
        outputs.append(export.residual_aperture(record,[hits[:2],hits[2:]],plane=plane,
                                                origin_m=origin,u=u,v=v))
    return outputs


def check():
    packet,selections = scene()
    reference = sample(packet,selections,1)
    screens = sample(packet,selections,100)
    for first,last in zip(reference,screens):
        assert first["identity"]==last["identity"]
        np.testing.assert_allclose(first["phase_rad"],last["phase_rad"],atol=1e-10,rtol=0)
    assert screens[0]["identity"]["design_id"]==screens[1]["identity"]["design_id"]
    assert screens[0]["identity"]["instance_path"]!=screens[1]["identity"]["instance_path"]
    job = build(4)
    job["case"]["optics"]["packet"] = solve(source="synthetic residual",plane=screens[1]["plane"],
        origin_nm=[-500,-500],target_origin_nm=[-700,-700],shape=[8,8],
        dx_nm=200,dy_nm=200,gap_nm=100000,subcells=10)
    result = port_cameras.solve(**job)
    return dict(screens=screens,step=result["thermal"]["steps"][-1],
                transmitted_W=result["cameras"]["transmitted"]["response"]["totals"]["power_on_pixels_W"])


if __name__=="__main__":
    print(json.dumps(check(),allow_nan=False))
