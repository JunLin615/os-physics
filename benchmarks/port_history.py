"""Synthetic delayed two-axis readout, fixed and translating arrays."""
import json
from port_cameras import build

job = build(4)
job["case"]["steps"] = [dict(dt_s=.01,power_factor=f) for f in (.5,0.,1.)]
for key in ("reflected","transmitted"):
    arm = job[key]
    arm["detector"].update(full_well_e=1e6)
    for row in arm["detector"]["quantum_efficiency"]["rows"]:
        row["qe"] *= 1e-7
    arm["tau_s"] = .003
job["transmitted"]["poses"] = [dict(time_s=0.,center_uv_mm=[0.,0.]),
    dict(time_s=.021,center_uv_mm=[.0001,-.00005],distance_m=3.2e-6)]
job.update(windows_s=[[0.,.01],[.01,.02],[.02,.03]],
           calibration_rad_m=[[-10,0,10,0],[0,10,0,10]])
print(json.dumps(job))
