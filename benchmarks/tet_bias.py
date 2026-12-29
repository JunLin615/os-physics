"""Reflect the tetrahedral diagonal at fixed plate coordinates and heat input."""
import json
import math
import numpy as np
from os_physics import solve


def reflect(structure, n):
    # x fastest. Reverse z connectivity only, correcting element handedness.
    stride = (4*n+1)*(2*n+1)
    cells = np.array(structure["tetrahedra"])
    reflected = cells + (n - 2*(cells//stride))*stride
    return dict(structure, tetrahedra=reflected[:, [0,2,1,3]].tolist())


def tilt(structure, ids, temperature):
    x = np.array(structure["nodes_m"])[ids]
    fields = solve(dict(kind="solid", delta_K=(temperature-300).tolist(), **structure))
    d = np.array(fields["displacement_m"])[ids]
    pose = solve(dict(kind="transfer", operation="pose", points_m=x.tolist(),
                      displacement_m=d.tolist(), frame="bench", source="synthetic plate"))
    r = pose["rotation"]
    return math.atan2(r[0][2],r[2][2])


def run():
    from spatial_budget import optics, plate
    heat = dict(optics(8)["heat"], cell_edges_m=[[5e-8,0,0],[0,5e-8,0]])
    for n in (2,4):
        case = plate(n, heat)
        nominal = case["structure"]
        mirrored = reflect(nominal, n)
        t = np.array(solve(case)["temperature_K"])
        check = np.array(solve(dict(case, structure=mirrored))["temperature_K"])
        symmetric = t.reshape(n+1,-1)
        symmetric = (.5*(symmetric + symmetric[::-1])).ravel()
        top = np.array(case["observe"])
        mid = top + (n//2)*(4*n+1)*(2*n+1)
        for order in (1,2):
            structures = [dict(s, order=order) for s in (nominal,mirrored)]
            values = [tilt(s,top,t) for s in structures]
            control = [tilt(s,mid,symmetric) for s in structures]
            if abs(sum(control)) > 1e-11:
                raise ValueError("paired midplane responses violate reflection symmetry")
            print(json.dumps(dict(n=n, order=order, max_temperature_change_K=float(np.max(abs(check-t))),
                                  entrance_rad=values, symmetric_midplane_rad=control)), flush=True)


if __name__ == "__main__":
    run()
