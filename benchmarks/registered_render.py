"""Native OS Mech pick through hot physical fields and OS Render spatial query."""
import json
import numpy as np
from os_render.scene import compile_scene
from os_render.spatial import prepare, query
from os_physics import export, import_contact
from instrument_loop import build_case


def check():
    case = build_case()
    job = case["instrument"]
    obs = import_contact.solve(**case)["observations"]["optic"]
    identity = None
    for scale in (1.,100.):
        packet = export.render_registered(job["packet"],job["pick"],obs,1,source="synthetic",
                                          magnification=scale,expected=identity)
        identity = packet["identity"]
        meshes = compile_scene(packet["scene"],{})
        index,_ = prepare(None,meshes,{},lambda:None)
        start = packet["scene"]["objects"][0]
        point = np.mean(np.array(start["vertices"])[start["triangles"][0]],axis=0)
        ray = dict(origin=(point-[10,0,0]).tolist(),direction=[1,0,0])
        hit = query(meshes,index,[ray],1,lambda:None)[0]["hits"][0]
        sample = export.render_hit(packet,hit)
        if scale==1.:
            reference = sample
        else:
            for key in ("temperature_K","displacement_m","residual_m","deformed_m"):
                np.testing.assert_allclose(sample[key],reference[key],atol=1e-14,rtol=1e-13)
    return sample


if __name__=="__main__":
    print(json.dumps(check(),allow_nan=False))
