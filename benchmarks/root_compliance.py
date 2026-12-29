"""Vary root compliance independently from the back strip, keeping the thermostat."""
import argparse
import json
import math
from os_physics import solve
from foundation import case, optics


def compliant(heat, width, stiffness, root):
    model = case(heat, width, stiffness)
    mesh = solve(dict(kind="mesh", shape=[16,8,4], size_m=[1.6e-6,4e-7,2e-7],
                      frame="bench", mirror_axes="z"))
    model["structure"]["fixed"] = []
    model["structure"]["foundations"].append(dict(faces=mesh["faces"]["x-"], stiffness_N_m3=root))
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hex", action="store_true")
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    heat = optics(8)["heat"]
    levels = (1.3e17, 1.3e18)
    supports = [(w,k) for k in levels for w in (.1,.2)]
    if args.emit:
        print(json.dumps(compliant(heat,.2,levels[0],levels[0])))
    elif args.hex:
        from hex_reference import sweep
        for root in levels:
            for row in sweep(heat,16,4,4,supports,root_splits=2,root_stiffness_N_m3=root):
                print(json.dumps(row), flush=True)
    else:
        for root in levels:
            for w,k in supports:
                result = solve(compliant(heat,w,k,root))
                r = result["pose"]["rotation"]
                print(json.dumps(dict(root_stiffness_N_m3=root, stiffness_N_m3=k, clamp_width_um=w,
                                      tilt_y_rad=math.atan2(r[0][2],r[2][2]),
                                      force_N=result["structure"]["foundation_force_N"])), flush=True)
