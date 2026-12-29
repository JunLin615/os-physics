"""Two slabs in series with independent grids and finite interface conductance."""
import json
import numpy as np
from os_physics import solve


def slabs(left=2, right=3):
    def grid(n, start):
        return solve(dict(kind="mesh", shape=[1,n,n], size_m=[.01]*3, frame="bench",
                          origin_m=[start,0,0]))
    a, b = grid(left, 0), grid(right, .01)
    offset = len(a["nodes_m"])
    cells = a["tetrahedra"] + (np.array(b["tetrahedra"]) + offset).tolist()
    fixed = a["node_sets"]["x-"] + [i+offset for i in b["node_sets"]["x+"]]
    structure = dict(nodes_m=a["nodes_m"]+b["nodes_m"], frame="bench", tetrahedra=cells,
                     material_ids=[0]*len(cells), materials=[dict(E_Pa=70e9, nu=.2, alpha_per_K=1e-5)],
                     fixed=[3*i+j for i in fixed for j in range(3)])
    faces = a["faces"]["x-"]
    points = np.array(a["nodes_m"])[faces].mean(axis=1)
    return dict(kind="assembly", structure=structure, triangles=faces, conductivity_W_mK=[10],
                observe=a["node_sets"]["x+"], fixed_K={str(i+offset):300 for i in b["node_sets"]["x+"]},
                reference_K=300, absorption=dict(points_m=points.tolist(), frame="bench",
                    total_W=1, power_W=[1/len(faces)]*len(faces), source="synthetic uniform 1 W"),
                thermal_interfaces=[dict(a=a["faces"]["x+"], h_W_m2K=1000,
                                         b=(np.array(b["faces"]["x-"])+offset).tolist())])


if __name__ == "__main__":
    print(json.dumps(slabs()))
