"""Optional cross-engine check of a probe on a moving heated surface."""
import json
from math import isclose, pi
from pathlib import Path
from os_photonics import solve
from os_physics.feedback import iterate

root = Path(__file__).resolve().parents[1]
case,beam,law = [json.loads((root/p).read_text()) for p in
                 ("examples/assembly.json","studies/beam.json","studies/feedback.json")]
# Fix the z datum at the heat sink, leaving the loaded face free to move.
case["structure"].update(order=2,fixed=[0,1,4,5,8,11])
result = iterate(case,beam,solve,**law)
surface = result["surface"]
probe = dict(task="thermo", reference_K=300, max_distance_m=1e-9, wavelength_nm=600,
             angle_deg=0,polarization="s",points_m=result["absorption"]["points_m"],
             surface=surface,stack=dict(substrate_n=1,layers=[
                 dict(n=1.5,thickness_nm=100,dn_dK=1e-4,expansion_per_K=1e-5)]))
samples = solve(probe)["result"]["samples"]
for sample,d in zip(samples,surface["displacement_m"]):
    assert isclose(sample["shift_rad"],4*pi*d[2]/600e-9,abs_tol=1e-12)
assert abs(samples[0]["shift_rad"])>1e-3
print(json.dumps(dict(first=result["trace"][0],last=result["trace"][-1],
                      temperature_K=surface["temperature_K"], displacement_m=surface["displacement_m"],
                      shift_rad=[sample["shift_rad"] for sample in samples])))
