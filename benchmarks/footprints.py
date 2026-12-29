"""Separate subcell heat reconstruction from center-point transfer."""
import json
import math
from spatial_budget import optics, plate
from os_physics import solve


def run():
    for s in (1, 4, 8):
        field = optics(s)
        heat = dict(field["heat"], cell_edges_m=[[4e-7/s,0,0],[0,4e-7/s,0]])
        for n in (1,2,4):
            case = plate(n, heat)
            result = solve(case)
            p = result["projection"]
            r = result["pose"]["rotation"]
            if abs(p["mapped_W"] - heat["total_W"]) > 1e-15 or abs(result["balance_W"]) > 1e-12:
                raise ValueError("check footprint projection or thermal balance")
            higher = None
            if s == 8:
                case["structure"]["order"] = 2
                q = solve(case)["pose"]["rotation"]
                higher = math.atan2(q[0][2], q[2][2])
            print(json.dumps(dict(s=s, n=n, peak_K=max(result["temperature_K"]),
                                  quadratic_tilt_y_rad=higher, tilt_y_rad=math.atan2(r[0][2],r[2][2]),
                                  mapped_W=p["mapped_W"], uncovered_m2=p["uncovered_m2"],
                                  thermal_error_W=result["balance_W"],
                                  centroid_shift_m=p["covered_centroid_shift_m"])))


if __name__ == "__main__":
    run()
