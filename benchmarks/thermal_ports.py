"""Synthetic moving sheet. Check a grid against fresh direct front and rear probes."""
import json
import math
import numpy as np

from os_physics import instrument


def compare():
    from os_photonics import solve

    def layers(t):
        return [dict(n=[2.+.001*(t-300), .01+.0001*(t-300)], thickness_nm=80+.01*(t-300)),
                dict(n=[1.4, 0.], thickness_nm=45)]

    def pair(t, angle):
        return [solve(dict(task="filmports", wavelength_nm=532, angle_deg=angle,
                           incident_n=1., substrate_n=1.5, layers=layers(t), polarization=pol))
                for pol in ("s", "p")]

    grid = instrument.filmports_grid("sheet", [[pair(t, a) for a in (29, 31)] for t in (295, 305)],
                                     source="synthetic", temperature_K=[295, 305])
    table = dict(stops=[], max_hits=2, **json.loads(json.dumps(grid)))
    errors = {}
    for rear in (False, True):
        n, substrate, sign = (1.5, 1., 1) if rear else (1., 1.5, -1)
        for angle, temp in [(29, 295), (31, 305), (30, 300)]:
            stack = layers(temp)
            law = dict(model="photonics", source="synthetic", temperature_K=[290, 310],
                       wavelength_nm=532, reference_K=300, reenter=True, incident_n=n,
                       substrate_n=substrate, layers=[dict(n=l["n"][0], k=l["n"][1],
                       thickness_nm=l["thickness_nm"], dn_per_K=0., dk_per_K=0.)
                       for l in (stack[::-1] if rear else stack)])
            side = "back_coatings" if rear else "coatings"
            direct = {"stops": [], "max_hits": 2, side: {"sheet": law}}
            slope = -sign*math.tan(math.asin(math.sin(math.radians(angle))/n))
            faces = {}
            for name, z in [("sheet", 0.), ("sensor", .5*sign)]:
                motion = [[0., 0., slope*x if name == "sheet" else 0.] for x in (-1., 2., -1.)]
                faces[name] = dict(frame="bench", face=["window", name], nodes=[0, 1, 2],
                    points_m=[[-1., -1., z], [2., -1., z], [-1., 2., z]], triangles=[[0, 1, 2]],
                    history=[dict(time_s=1, temperature_K=[temp]*3, displacement_m=motion)])
            path = [dict(observation="sensor", responsivity_A_W=.5)]
            q = math.sqrt(.5)
            beam = dict(origins_m=[[0., 0., -.25*sign]], directions=[[0., 0., sign]], power_W=[2.],
                        absorptance=0., incident_n=n, jones_xyz=[[[0., q], [q, 0.], [0., 0.]]])
            hits = []
            for scene in (table, direct):
                result = instrument.trace_path(faces, "sheet", 0, beam, path, scene=scene)
                assert abs(result["balance_error_W"]) < 1e-12
                hits.append(result["hops"][0]["hits"][0])

            def error(*keys):
                return max(float(np.max(np.abs(np.subtract(hits[0][k], hits[1][k])))) for k in keys)
            power = error("reflected_W", "absorbed_W", "transmitted_W")
            field = error("reflected_jones_xyz", "transmitted_jones_xyz")
            if temp != 300:
                assert max(power, field) < 1e-10
            errors[f"{side} {temp} K"] = dict(power_W=power, normalized_field=field,
                                               absorbed_W=hits[0]["absorbed_W"])
    return errors


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2))
