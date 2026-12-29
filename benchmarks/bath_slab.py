"""Two-sided thermal step and support reactions against a continuum series."""
import argparse
import json
import math

import numpy as np
from scipy.optimize import brentq

from os_physics import solve


def reference(terms=12, fourier=1.):
    # Bi=2. Even eigenfunctions cos(mu z/L) about the midplane.
    surface = average = 0.
    for j in range(terms):
        mu = brentq(lambda m: m*np.tan(m)-2, j*np.pi, (j+.5)*np.pi-1e-10)
        amplitude = 4*math.sin(mu)/(2*mu+math.sin(2*mu))*math.exp(-mu**2*fourier)
        surface += amplitude*math.cos(mu)
        average += amplitude*math.sin(mu)/mu
    mean_rise = 5*(1-average)
    pressure = 2e-5*.001*mean_rise/(.001/70e9+1/2e12+1/5e12)
    return dict(surface_K=305-5*surface, mean_rise_K=mean_rise,
                bottom_m=-pressure/2e12, top_m=pressure/5e12)


def slab(n, steps, mirrored=False):
    mesh = solve(dict(kind="mesh", frame="bench", shape=[2,2,n], size_m=[.001]*3,
                      mirror_axes="xyz" if mirrored else ""))
    cells = mesh["tetrahedra"]
    faces = [mesh["faces"][name] for name in ("z-", "z+")]
    # Pin in-plane rigid modes. Normal spring pressures carry the z reaction.
    solid = dict(frame="bench", nodes_m=mesh["nodes_m"], tetrahedra=cells,
                 materials=[dict(E_Pa=70e9, nu=0, alpha_per_K=2e-5)],
                 material_ids=[0]*len(cells), fixed=[0,1,7],
                 foundations=[dict(faces=f, normal_N_m3=k, tangent_N_m3=0)
                              for f,k in zip(faces,(2e12,5e12))])
    return dict(kind="assembly", structure=solid, conductivity_W_mK=[6], triangles=faces[0],
                reference_K=300, observe=mesh["node_sets"]["z+"], fixed_K={},
                absorption=dict(frame="bench", source="dark", points_m=[[0,0,0]],
                                power_W=[0], total_W=0),
                thermal_baths=[dict(faces=f, h_W_m2K=2.4e4, bath_K=305) for f in faces],
                initial_K=[300]*len(mesh["nodes_m"]), capacity_J_m3K=[2.4e6],
                times_s=np.linspace(0,.1,steps+1).tolist())


def measure(case):
    result = solve(case)
    faces = result["thermal_baths"]
    surfaces = [305 + b["heat_W"]/(2.4e4*b["area_m2"]) for b in faces]
    motion = result["structure"]["foundation_resultants"]
    mass = np.asarray(result["capacity_J_K"])
    mean = mass @ (np.asarray(result["temperature_K"])-300)/mass.sum()
    return dict(surface_K=float(np.mean(surfaces)), mean_rise_K=float(mean),
                bottom_m=motion[0]["mean_displacement_m"][2],
                top_m=motion[1]["mean_displacement_m"][2])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, nargs=2, metavar=("LAYERS","STEPS"))
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(slab(*args.emit)))
    else:
        exact = reference()
        print(json.dumps(exact))
        for n, steps in ((2,8), (2,64), (4,64), (8,64), (8,256), (16,256)):
            for mirror in (False, True):
                values = measure(slab(n, steps, mirror))
                print(json.dumps(dict(n=n, steps=steps, mirror=mirror,
                                      errors={k:values[k]-v for k,v in exact.items()})))
