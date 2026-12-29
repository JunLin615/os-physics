"""Check the effect of correlated clock errors on an eight-sensor array."""
import argparse
import json

from os_physics.modal_design import solve
if __package__:
    from .exposure_jitter import comparison
else:
    from exposure_jitter import comparison


def case(rho, delay_us):
    data = comparison(4, 0, 350)
    for params in data["parameter_cases"].values():
        params["jitter_correlation"] = rho
        params["exposure_windows_s"] = [[a+delay_us*1.e-6, b+delay_us*1.e-6]
                                         for a, b in data["ringdown"]["windows_s"]]
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", type=float, nargs=2, metavar=("RHO", "DELAY_US"))
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(*args.emit)))
    else:
        for us in (0, 50):
            for rho in (-.9, 0., .5, .9):
                result = solve(**case(rho, us))["redundancy"]
                best = result["best"]
                print(json.dumps(dict(delay_us=us, rho=rho, feasible=result["within_joint_limit"],
                                      rms_nm_sqrt_kg=best and best["worst_rms_m_sqrt_kg"]*1.e9)))
