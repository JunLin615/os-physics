"""Separate backing shear stiffness from root compliance in bench coordinates."""
import argparse
import json
import math
import numpy as np

from os_physics import solve
from root_compliance import compliant, optics


def study_case(heat, shear_ratio):
    model = compliant(heat, .2, 1.3e17, 1.3e17)
    backing = model["structure"]["foundations"][0]
    kn = backing.pop("stiffness_N_m3")
    backing.update(normal_N_m3=kn, tangent_N_m3=kn*shear_ratio)
    return model


def assess(model):
    result = solve(model)
    fields = result["structure"]
    reactions = fields["foundation_resultants"]
    for key, tolerance in (("force_N",1e-15), ("moment_Nm",1e-21)):
        if np.linalg.norm(np.sum([row[key] for row in reactions], axis=0)) > tolerance:
            raise ArithmeticError("support reactions do not balance")
    if not math.isclose(sum(row["energy_J"] for row in reactions),
                        fields["foundation_energy_J"], rel_tol=1e-10):
        raise ArithmeticError("check energy partition")
    r = result["pose"]["rotation"]
    return dict(tilt_y_rad=math.atan2(r[0][2],r[2][2]),
                backing=reactions[0], root=reactions[1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=float)
    parser.add_argument("--hex", type=float, metavar="RATIO", help="independent shear check")
    args = parser.parse_args()
    heat = optics(8)["heat"]
    if args.hex is not None:
        from hex_reference import sweep
        rows = sweep(heat,16,4,4,[(.2,1.3e17)],root_splits=2,
                     root_stiffness_N_m3=1.3e17,shear_ratio=args.hex)
        print(json.dumps(next(rows)))
    elif args.emit is not None:
        print(json.dumps(study_case(heat,args.emit)))
    else:
        for ratio in (0.,.1,1.,10.):
            print(json.dumps(dict(ratio=ratio, **assess(study_case(heat,ratio)))), flush=True)
