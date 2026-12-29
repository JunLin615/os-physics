"""Temperature-dependent slab with a uniform synthetic face load."""
import json
import sys

import numpy as np

from os_physics import solve


def slab(n):
    mesh = solve(dict(kind="mesh", frame="bench", shape=[n, n, n], size_m=[.01]*3))
    cells = mesh["tetrahedra"]
    faces = mesh["faces"]["z+"]
    cold = mesh["node_sets"]["z-"]
    structure = dict(nodes_m=mesh["nodes_m"], frame="bench", tetrahedra=cells,
                     material_ids=[0]*len(cells), materials=[dict(E_Pa=7e10, nu=.2, alpha_per_K=1e-5)],
                     fixed=[3*i+j for i in cold for j in range(3)])
    return dict(kind="assembly", structure=structure, triangles=faces, conductivity_W_mK=[1],
                conductivity_law=dict(reference_K=[300], slope_W_mK2=[.02], range_K=[[290, 400]]),
                reference_K=300, fixed_K={str(i):300 for i in cold}, observe=mesh["node_sets"]["z+"],
                absorption=dict(points_m=np.array(mesh["nodes_m"])[faces].mean(axis=1).tolist(),
                                frame="bench", total_W=1, power_W=[1/len(faces)]*len(faces),
                                source="synthetic 1 W"))


def compare(n):
    model = slab(n)
    report = solve(model)
    rise = np.asarray(report["temperature_K"])[model["triangles"]]-300
    exact = (np.sqrt(5)-1)/.02
    return dict(n=n, mean_rise_K=float(rise.mean()), exact_K=exact,
                worst_error_K=float(abs(rise-exact).max()), balance_W=report["balance_W"])


if __name__ == "__main__":
    if "--emit" in sys.argv:
        print(json.dumps(slab(2)))
    else:
        for n in (1, 2, 4, 8):
            print(json.dumps(compare(n)))
