"""Controlled changes to the synthetic root and backing, in SI bench coordinates."""
import argparse
import json
import math

from os_physics import solve
from support_loads import optics, study_case


def case(heat, normal, tangent, h, bath_K):
    model = study_case(heat, tangent)
    back, root = model["structure"]["foundations"]
    back["normal_N_m3"] *= normal
    model.update(fixed_K={}, thermal_baths=[
        dict(faces=root["faces"], h_W_m2K=1e9, bath_K=300),
        dict(faces=back["faces"], h_W_m2K=h, bath_K=bath_K)])
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, choices=range(6))
    args = parser.parse_args()
    heat = optics(8)["heat"]
    trials = [(1,1,1e9,300), (10,1,1e9,300), (1,10,1e9,300),
              (1,1,1e8,300), (1,1,1e9,305), (1,10,1e8,300)]
    if args.emit is not None:
        print(json.dumps(case(heat, *trials[args.emit])))
    else:
        for normal, tangent, h, bath in trials:
            result = solve(case(heat, normal, tangent, h, bath))
            p = result["projection"]
            if p["uncovered_indices"] or abs(result["balance_W"]) > 1e-12:
                raise ArithmeticError("inspect coverage and heat ledger")
            r = result["pose"]["rotation"]
            print(json.dumps(dict(kn_N_m3=normal*1.3e17, kt_N_m3=tangent*1.3e17,
                                  h_W_m2K=h, bath_K=bath, peak_K=max(result["temperature_K"]),
                                  tilt_y_rad=math.atan2(r[0][2], r[2][2]),
                                  mapped_W=p["mapped_W"], balance_W=result["balance_W"],
                                  baths=result["thermal_baths"])), flush=True)
