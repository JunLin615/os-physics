"""Symmetric-through-thickness connectivity on the finite footprint plate."""
import json
import math
import numpy as np
from os_physics import solve
from spatial_budget import optics, plate
from tet_bias import tilt


def run():
    heat = dict(optics(8)["heat"], cell_edges_m=[[5e-8,0,0],[0,5e-8,0]])
    for n in (2,4):
        case = plate(n, heat, mirror_axes="z")
        mid = np.array(case["observe"]) + (n//2)*(4*n+1)*(2*n+1)
        for order in (1,2):
            case["structure"]["order"] = order
            out = solve(case)
            r = out["pose"]["rotation"]
            t = np.array(out["temperature_K"]).reshape(n+1,-1)
            control = tilt(case["structure"], mid, (.5*(t+t[::-1])).ravel())
            if abs(control) > 1e-12:
                raise ArithmeticError("midplane symmetry lost")
            print(json.dumps(dict(n=n, order=order, peak_K=float(t.max()),
                                  entrance_rad=math.atan2(r[0][2],r[2][2]),
                                  symmetric_midplane_rad=control)), flush=True)


if __name__ == "__main__":
    run()
