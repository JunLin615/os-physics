"""Independent thermal force and moment for a softening instrument rail."""
import argparse
import json

from os_physics import solve

if __package__:
    from .rail_forecast import rail
else:
    from rail_forecast import rail


def case(order=2, variable=True):
    model = rail(2, order)["model"]
    model["structure"]["traction_jump_count"] = 1
    mat = model["structure"]["materials"][0]
    mat["alpha_law"] = dict(slope_per_K2=[0., 2e-7, 0.], range_delta_K=[-1., 11.])
    if variable:
        mat["stiffness_law"] = dict(slope_per_K=-.02, range_delta_K=[-1., 11.])
    return model


def reference(power):
    # X=x/L. Thermal stress = -14 MPa (X - .15 X² - .01 X³).
    return -1400*.01**power*(1/(power+2)-.15/(power+3)-.01/(power+4))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit)))
    else:
        for order, variable in ((1, True), (2, True), (2, False)):
            result = solve(case(order, variable))["structure"]
            cut = result["force_sections"]["mid"]
            print(json.dumps(dict(order=order, variable=variable,
                                  force_error_N=cut["force_N"][1]-reference(0),
                                  moment_error_Nm=cut["moment_Nm"][2]-reference(1),
                                  traction_jump_Pa=result["traction_jumps"]["rms_Pa"])))
