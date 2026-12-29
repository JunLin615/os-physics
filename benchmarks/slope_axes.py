"""Distinguish thermal slope orientation from the axes of conductivity and expansion."""
import argparse
from copy import deepcopy
import json
import math

from os_physics.identify import solve as fit

if __package__:
    from .axis_alignment import case as alignment
else:
    from axis_alignment import case as alignment


def case(rotate=True):
    data = alignment()
    base, warm, cold = data["experiments"]
    data.update(source="synthetic affine section powers and free shear, independent 2 mW and 4 nm",
                initial=dict(first=.035, second=.005, expansion=0.),
                slope_scales=dict(first=.02, second=.02))
    if rotate:
        data["initial"]["yaw"] = .1
    runs = []
    for change, axis, held in [(10., 0, False), (10., 1, False), (-15., 0, True)]:
        model = deepcopy(base["model"])
        model["fixed_K"] = {str(i): 300+change+1000*(p[axis]-.005)
                            for i, p in enumerate(model["structure"]["nodes_m"])}
        model["heat_sections"] = dict(x=dict(origin_m=[.005]*3, normal=[1, 0, 0], side="plus"),
                                      y=dict(origin_m=[.005]*3, normal=[0, 1, 0], side="plus"))
        # In structure coordinates the slope has xx=.04, yy=0, xy=sqrt(3)/50.
        powers = ({"x": -.1*(10+.04*change), "y": -.1*change*math.sqrt(3)/50}
                  if axis == 0 else {"y": -.2})
        runs.append(dict(name=f"gradient {axis} at {change}", model=model, holdout=held,
                         observations=[
                             dict(path=f"heat_sections/{k}/net_W", value=v, sigma=.002)
                             for k, v in powers.items()]))
    runs.extend([warm, cold])
    prefix = "conductivity_law/slope_W_mK2/0/"
    bindings = {prefix+"principal_W_mK2/0": "first", prefix+"principal_W_mK2/1": "second",
                "structure/materials/0/principal_expansion/rotvec_rad/2": "expansion"}
    if rotate:
        bindings[prefix+"rotvec_rad/2"] = "yaw"
    for run in runs:
        model = run["model"]
        axes = model["conductivity_W_mK"][0]["axes"]
        slope = dict(axes=axes, principal_W_mK2=[.04, 0., 0.], rotvec_rad=[0., 0., 0.])
        model["conductivity_law"] = dict(reference_K=[300], range_K=[[275, 320]], slope_W_mK2=[slope])
        run["bindings"] = bindings.copy()
    data["experiments"] = runs
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["coaxial", "rotate"])
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit == "rotate")))
    else:
        for rotate in (False, True):
            r = fit(**case(rotate))
            print(json.dumps(dict(estimates=r["estimates"], std=r["std"], chi_square=r["chi_square"],
                                  transverse_W=r["holdout"][1]["predicted"])))
