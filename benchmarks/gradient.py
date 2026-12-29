"""Distributed 1 W input on a synthetic cube. Run from an installed checkout."""
import json
import numpy as np
from os_physics import solve


def gradient(n, order=1):
    L, alpha, conductivity = .01, 2e-5, 10
    mesh = solve(dict(kind="mesh", shape=[n]*3, size_m=[L]*3, frame="bench"))
    nodes = np.array(mesh["nodes_m"])
    sets = mesh["node_sets"]
    face = mesh["faces"]["z+"]
    structure = {k: mesh[k] for k in ("frame", "nodes_m", "tetrahedra")}
    # Symmetry in x,y and one z datum. Compatible with the exact displacement.
    structure.update(order=order, fixed=[3*i for i in sets["x-"]]+[3*i+1 for i in sets["y-"]]+[2],
                     materials=[dict(E_Pa=7e10, nu=.25, alpha_per_K=alpha)],
                     material_ids=[0]*len(mesh["tetrahedra"]))
    case = dict(kind="assembly", structure=structure, triangles=face,
                absorption=dict(source="synthetic", frame="bench", total_W=1,
                                points_m=nodes[face].mean(axis=1).tolist(),
                                power_W=[1/len(face)]*len(face)),
                fixed_K={i:300 for i in sets["z-"]}, reference_K=300,
                conductivity_W_mK=[conductivity], observe=sets["z+"])
    out = solve(case)
    x,y,z = nodes.T
    g = 1/(L**2*conductivity)
    exact = alpha*g*np.column_stack((x*z,y*z,(z*z-x*x-y*y)/2))
    error = np.array(out["structure"]["displacement_m"]) - exact
    stress = np.array(out["structure"]["stress_Pa"])
    return dict(order=order, bricks_per_edge=n, cells=len(stress), balance_W=out["balance_W"],
                max_temperature_error_K=float(np.max(abs(out["temperature_K"]-(300+g*z)))),
                nodal_rms_error_m=float(np.sqrt(np.mean(np.sum(error**2,axis=1)))),
                stress_rms_Pa=float(np.sqrt(np.mean(np.sum(stress[:,:3]**2,axis=1)
                                                        + 2*np.sum(stress[:,3:]**2,axis=1)))))


if __name__ == "__main__":
    for n in (1,2,4):
        print(json.dumps(gradient(n)))
    print(json.dumps(gradient(2, order=2)))
