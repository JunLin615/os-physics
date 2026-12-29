"""Synthetic suspended heater inside an isothermal cubic shell."""
import json
import sys
import numpy as np
from os_physics import solve


def case(power=9):
    shell = solve(dict(kind="mesh", frame="bench", shape=[3]*3, size_m=[.3]*3))
    # Remove the middle brick. Map a unit brick's reversed faces onto its hole.
    insert = solve(dict(kind="mesh", frame="bench", shape=[1]*3,
                        size_m=[.05]*3, origin_m=[.125]*3))
    middle = np.arange(64).reshape(4,4,4)[1:3,1:3,1:3].ravel()
    cells = [c for c in shell["tetrahedra"] if not set(c).issubset(middle)]
    faces = np.vstack(list(insert["faces"].values()))
    cavity = dict(faces=middle[faces[:,::-1]].tolist()+(64+faces).tolist(),
                  emissivity=[1.]*12+[.6]*12, source="synthetic inner heater", power=power)
    cells += (64+np.array(insert["tetrahedra"])).tolist()
    structure = dict(frame="bench", nodes_m=shell["nodes_m"]+insert["nodes_m"],
                     tetrahedra=cells, material_ids=[0]*len(cells),
                     fixed=list(range(192))+[192,193,194,196,197,200],
                     materials=[dict(E_Pa=7e10,nu=.25,alpha_per_K=1e-5)])
    return dict(kind="assembly", structure=structure, cavities=[cavity],
                conductivity_W_mK=[100.], fixed_K={str(i):300. for i in range(64)},
                reference_K=300, observe=[68,69,70,71],
                triangles=(64+np.array(insert["faces"]["z+"])).tolist(),
                absorption=dict(source="synthetic top film",frame="bench",power_W=[1],total_W=1,
                                cell_edges_m=[[0,.05,0],[.05,0,0]], points_m=[[.15,.15,.175]]))


if __name__ == "__main__":
    model = case()
    if "--emit" in sys.argv:
        print(json.dumps(model))
    else:
        result = solve(model)
        print(json.dumps(dict(heater_K=result["temperature_K"][64:],
                              shell_W=sum(result["sink_W"][:64]),
                              heater_W=sum(result["cavities"][0]["outward_W"][12:]),
                              balance_W=result["balance_W"])))
