"""Offline scattering matrices versus live reversed film probes on the same ray."""
from copy import deepcopy
import json

import numpy as np

from os_physics import instrument


def compare():
    from os_photonics import solve

    layers = [dict(n=[2., .01], thickness_nm=80), dict(n=[1.4, 0.], thickness_nm=45)]
    request = dict(task="filmports", wavelength_nm=532, angle_deg=30,
                   incident_n=1., substrate_n=1.5, layers=layers)
    packets = [solve(dict(request, polarization=pol)) for pol in ("s", "p")]
    scene = dict(stops=[], max_hits=2, **instrument.filmports(
        "sheet", *packets, source="Synthetic two-layer stack", temperature_K=[295, 305]))
    live = deepcopy(scene)
    live["back_coatings"]["sheet"] = dict(
        model="photonics", source="Synthetic reversed stack", temperature_K=[295, 305],
        wavelength_nm=532, reference_K=300, reenter=True, incident_n=1.5, substrate_n=1.,
        layers=[dict(n=layer["n"][0], k=layer["n"][1], thickness_nm=layer["thickness_nm"],
                     dn_per_K=0., dk_per_K=0.) for layer in reversed(layers)])

    def plane(z):
        return dict(frame="bench", face=["window", str(z)], nodes=[0, 1, 2],
                    points_m=[[0., 0., z], [2., 0., z], [0., 2., z]],
                    triangles=[[0, 1, 2]], history=[dict(time_s=1, temperature_K=[300]*3,
                    displacement_m=[[0., 0., 0.]]*3)])

    faces = dict(sheet=plane(0.), sensor=plane(.5))
    path = [dict(observation="sensor", responsivity_A_W=.5)]
    q = np.sqrt(.5)
    beam = dict(origins_m=[[.1, .2, -.5]], directions=[[1/3, 0., np.sqrt(8)/3]], power_W=[2.],
                absorptance=0., incident_n=1.5, jones_xyz=[[[0., 2/3], [q, 0.], [0., -q/3]]])
    results = [instrument.trace_path(faces, "sheet", 0, beam, path, scene=law) for law in (scene, live)]
    offline, direct = [r["hops"][0]["hits"][0] for r in results]
    errors = {}
    for key in ("reflected_W", "transmitted_W", "absorbed_W", "reflected_jones_xyz",
                "transmitted_jones_xyz"):
        errors[key] = float(np.max(np.abs(np.subtract(offline[key], direct[key]))))
        np.testing.assert_allclose(offline[key], direct[key], atol=1e-10, rtol=0)
    return dict(detected_W=results[0]["detected_W"], film_W=offline["absorbed_W"],
                reflected_W=offline["reflected_W"], max_absolute_difference=errors)


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2))
