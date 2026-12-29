"""Compare distributed tetrahedral springs with the independent strip study."""
import argparse
import json
import math
from os_physics import solve
from spatial_budget import optics, plate


def case(heat, width_um, stiffness):
    model = plate(4, dict(heat, cell_edges_m=[[5e-8,0,0],[0,5e-8,0]]), mirror_axes="z")
    solid = model["structure"]
    mesh = solve(dict(kind="mesh", shape=[16,8,4], size_m=[1.6e-6,4e-7,2e-7],
                      frame="bench", mirror_axes="z"))
    faces = [face for face in mesh["faces"]["z+"]
             if max(mesh["nodes_m"][i][0] for i in face) <= width_um*1e-6+1e-16]
    solid.update(order=2, foundations=[dict(faces=faces, stiffness_N_m3=stiffness)])
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", nargs=2, type=float, metavar=("WIDTH_UM","K_N_M3"))
    args = parser.parse_args()
    heat = optics(8)["heat"]
    if args.emit:
        if args.emit[0] not in (.1,.2,.3):
            parser.error("select 0.1, 0.2 or 0.3 µm")
        print(json.dumps(case(heat, *args.emit)))
    else:
        for width in (.1, .2):
            for k in (1.3e17, 1.3e18):
                result = solve(case(heat, width, k))
                r = result["pose"]["rotation"]
                p = result["projection"]
                print(json.dumps(dict(width_um=width, stiffness_N_m3=k,
                                      tilt_y_rad=math.atan2(r[0][2],r[2][2]),
                                      peak_K=max(result["temperature_K"]),
                                      mapped_W=p["mapped_W"], uncovered=p["uncovered_indices"],
                                      balance_W=result["balance_W"])), flush=True)
