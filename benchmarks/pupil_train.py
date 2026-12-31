"""Synthetic finite gap in an unfolded pair of heated, nominally corrected pupils."""
import json
import sys

import numpy as np
from os_photonics.finite_aperture import solve
from os_physics import port_cameras, pupil_train
from heated_pupil import drum, scene, build


def example(subcells=8):
    packet,picks = scene(picks_only=True)
    stations = []
    for item,p,q in zip(packet["instances"],picks,[1000.,2000.]):
        spec = drum(packet,item,p["pick"],q,inputs=True)
        x = max(r[0] for r in spec["mesh"]["nodes_m"])
        stations.append(dict(spec,origin_m=[x,-.5e-6,.003-.5e-6],u=[0,1,0],v=[0,0,1],
                             absorptance=.02,ray_clearance_m=.001))
    plane = dict(ex=[[[1,0]]*2]*2,ey=[[[0,1]]*2]*2,field_unit_v_m=1e7,
                 wavelength_nm=500,dx_nm=1000,dy_nm=1000)
    gap = dict(target_origin_nm=[-500,-500],shape=[2,2],dx_nm=1000,dy_nm=1000,
               gap_nm=20000,subcells=subcells)
    return dict(packet=packet,source="synthetic unfolded pupils",plane=plane,
                origin_nm=[-500,-500],first=stations[0],following=[dict(station=stations[1],gap=gap)])


def returns(rounds=2):
    job = example()
    job["first"].update(finite=True,thermal_rounds=rounds)
    job["following"][0]["station"]["finite"] = True
    job["following"].append(dict(station=job["first"],gap=job["following"][0]["gap"]))
    job["feedback"] = dict(iterations=10,tolerance_W=1e-10)
    return job


def check(job=None):
    result = pupil_train.solve(**(job or example()))
    a,b,*tail = [s["audit"] for s in result["stations"]]
    np.testing.assert_allclose(a["absorbed_W"],.02*4e-12*1e14/376.730313,rtol=1e-13)
    for r in result["stations"]:
        audit = r["audit"]
        assert r["screen"]["triangle_count"]>=2
        assert np.max(np.subtract(r["screen"]["temperature_K"],audit["cold_temperature_K"]))>0
        np.testing.assert_allclose(audit["incident_W"],audit["absorbed_W"]+audit["reflected_W"],rtol=1e-13)
    job = build(4)
    job["case"]["optics"]["packet"] = solve(source=result["source"],plane=result["plane"],
        origin_nm=result["origin_nm"],target_origin_nm=[-700,-700],shape=[8,8],
        dx_nm=200,dy_nm=200,gap_nm=100000,subcells=10)
    capture = port_cameras.solve(**job)
    if tail:
        assert result["feedback"]["converged"]
        np.testing.assert_allclose(a["thermal_increment_W"],a["absorbed_W"]+tail[0]["absorbed_W"])
    return dict(a=a,b=b,returns=tail,feedback=result.get("feedback"),transmitted_W=capture["cameras"]["transmitted"]["response"]["totals"]["power_on_pixels_W"])


if __name__=="__main__":
    job = returns() if "--returns" in sys.argv else example()
    print(json.dumps(job if "--job" in sys.argv else check(job),allow_nan=False))
