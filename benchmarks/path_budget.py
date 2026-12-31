"""Prescribed synthetic collimated cell between two heated faces."""
import json

from hot_paths import job


def example():
    data = job()
    data.pop("bundle")
    def cell(v):
        return [[[v,0]]]
    wave = dict(plane=dict(ex=cell(1),ey=cell(0),field_unit_v_m=2e4,
                dx_nm=20000,dy_nm=20000,wavelength_nm=500),
                ez_V_m=cell(0),H_A_m=dict(x=cell(0),y=cell(2e4/376.730313),z=cell(0)),
                flux_z_W_m2=[[2e8/376.730313]])
    data["coherent"] = dict(center_m=[.012,.0002,.0031],axes=[[0,1,0],[0,0,-1]],order=1,
                            branches=[dict(wave=wave,offset_m=[0,0])])
    data["refinement"] = dict(truncated_W=1e-7,change_W=1e-7,change_m=1e-8,change_K=1e-5,
         levels=[dict(order=i,max_hits=h,ray_budget=5000) for i,h in enumerate([4,24,28],1)])
    return data


if __name__=="__main__":
    print(json.dumps(example()))
