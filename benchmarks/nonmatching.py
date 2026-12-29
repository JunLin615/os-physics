"""Two deformable slabs on different grids under a synthetic preload."""
import json
import numpy as np
from os_physics import solve


def contact(left=2, right=3):
    grids = [solve(dict(kind="mesh", shape=[1,n,n], frame="bench", size_m=[.01]*3,
                        origin_m=[i*.01,0,0])) for i,n in enumerate((left,right))]
    a, b = grids
    offset = len(a["nodes_m"])
    cells = a["tetrahedra"] + (np.array(b["tetrahedra"]) + offset).tolist()
    cold = [i+offset for i in b["node_sets"]["x+"]]
    hot = a["node_sets"]["x-"]
    structure = dict(nodes_m=a["nodes_m"] + b["nodes_m"], frame="bench", tetrahedra=cells,
                     material_ids=[0]*len(cells), materials=[dict(E_Pa=1e9, nu=0)],
                     fixed=[3*i+j for i in hot + cold for j in range(3)])
    return dict(kind="surface_contact", structure=structure,
                metadata=dict(source="synthetic nonmatching preload"),
                patches=[dict(faces=a["faces"]["x+"], other=(np.array(b["faces"]["x-"])+offset).tolist(),
                              nonmatching=True, kn_Pa_m=1e11, kt_Pa_m=1e10,
                              mu=.3, preload_Pa=3e5, slope_W_KN=.01)],
                thermal=dict(reference_K=300, fixed_K={str(i):320 if i in hot else 290 for i in hot+cold},
                             nodal_power_W=[0.]*len(structure["nodes_m"]), conductivity_W_mK=[10.]),
                relaxation=1., steps=[{}])


if __name__ == "__main__":
    print(json.dumps(contact()))
