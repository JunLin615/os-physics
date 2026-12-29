"""Can a second in-plane gradient distinguish a mounting error from conductivity?"""
import argparse
from copy import deepcopy
import json
import math

from os_physics.identify import solve as fit
if __package__:
    from .tensor_fit import study
else:
    from tensor_fit import study


def case(mode="joint"):
    data = study()
    data["initial"].update(along=9., across=3.)
    x, _, diagonal = data["experiments"]
    # 40 degrees in the bench xy plane, exactly five degrees below nominal.
    t = math.radians(80.)
    xx, xy, yy = 6+4*math.cos(t), 4*math.sin(t), 6-4*math.cos(t)
    x["observations"][0]["value"] = -.1*xx
    x["observations"][1]["value"] = -.1*xy
    diagonal["observations"] = [dict(path="heat_sections/y/net_W", value=-.1*(xy+yy), sigma=.002)]
    y = deepcopy(x)
    y.update(name="lateral", holdout=mode != "joint")
    y["model"]["fixed_K"] = {str(i): 300+1000*p[1]
                             for i, p in enumerate(y["model"]["structure"]["nodes_m"])}
    y["observations"] = [dict(path="heat_sections/y/net_W", value=-.1*yy, sigma=.002)]
    data["experiments"].append(y)
    if mode != "fixed":
        data["initial"]["yaw"] = 0.
        for run in data["experiments"]:
            run["model"]["conductivity_W_mK"][0]["rotvec_rad"] = [0., 0., 0.]
            run["bindings"]["conductivity_W_mK/0/rotvec_rad/2"] = "yaw"
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = ["fixed", "free", "joint"]
    parser.add_argument("--emit", choices=modes)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit)))
    else:
        for mode in modes:
            result = fit(**case(mode))
            print(json.dumps(dict(mode=mode, **{k: result[k] for k in
                             ("rank", "estimates", "std", "holdout")})))
