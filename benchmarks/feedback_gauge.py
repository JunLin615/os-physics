"""Optional optical cross-check of the mean motion of a heated triangular gauge."""
import json
from math import pi
from pathlib import Path

import numpy as np

from os_physics import solve
from os_physics.feedback import iterate
from os_physics.patch_motion import solid_surface, strain


def inputs():
    root = Path(__file__).resolve().parents[1]
    case, beam, law = [json.loads((root/p).read_text()) for p in
                       ("examples/assembly.json", "studies/beam.json", "studies/feedback.json")]
    case["structure"].update(order=2, fixed=[0,1,4,5,8,11])
    return case, beam, law


def compare(case, fields, optical):
    body = case["structure"]
    face, = case["triangles"]
    corners = np.asarray(body["nodes_m"])[face]
    points = np.vstack(((corners+np.roll(corners,1,axis=0))/2, corners.mean(axis=0)))
    state = fields["structure"]
    data = solid_surface(frame=body["frame"], nodes_m=body["nodes_m"],
                         triangles=[face], snapshots=[state,state])
    gauge = strain(**data, axis=[1,0,0], times_s=[0,1], window_s=[0,1], pose=True,
                   patch=dict(nodes_m=corners.tolist(), triangles=[[0,2,1]]))
    surface = solve(dict(kind="transfer", operation="surface", frame=body["frame"],
                         mesh_frame=body["frame"], nodes_m=body["nodes_m"], triangles=[face],
                         source="synthetic triangular gauge", points_m=points.tolist(),
                         temperature_K=fields["temperature_K"],
                         **{k: state[k] for k in ("displacement_m","mid_edges","mid_displacement_m")}))
    if surface["uncovered_indices"]:
        raise ValueError("incomplete surface transfer")
    probe = dict(task="thermo", reference_K=300, max_distance_m=1e-9, wavelength_nm=600,
                 angle_deg=0, polarization="s", points_m=points.tolist(), surface=surface,
                 stack=dict(substrate_n=1, layers=[
                     dict(n=1.5, thickness_nm=100, dn_dK=1e-4, expansion_per_K=1e-5)]))
    samples = optical(probe)["result"]["samples"]
    phase = np.asarray([s["shift_rad"] for s in samples])
    scale = 4*pi/600e-9
    expected = scale*np.asarray(surface["displacement_m"])[:,2]
    if phase.shape != (4,) or not np.allclose(phase, expected, rtol=0., atol=1e-10):
        raise ValueError("inconsistent geometric reflection phases")
    mean = float(phase[:3].mean())
    displacement = gauge["pose"]["mean_m"][2]
    return dict(points_m=points.tolist(), shift_rad=phase.tolist(), mean_shift_rad=mean,
                centroid_bias_rad=float(phase[3]-mean), mean_z_m=displacement,
                closure_rad=mean-scale*displacement, mean_strain=gauge["mean_strain"])


if __name__ == "__main__":
    from os_photonics import solve as optical
    case, beam, law = inputs()
    result = iterate(case, beam, optical, **law)
    print(json.dumps(dict(last=result["trace"][-1],
                          gauge=compare(case,result["assembly"],optical)), allow_nan=False))
