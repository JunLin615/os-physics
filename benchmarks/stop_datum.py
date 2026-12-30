"""Compare equivalent support locations using independent synthetic displacement readings."""
import argparse
import json

from os_physics import solve
from .stop_calibration import case as training, summary


def case(depth=0, shifted=False, relative=False, neighborhood=False, zero_shift_nm=None):
    data = training(depth)
    s = 40.e-9 if shifted else 0.
    half = 2.e-9 if neighborhood else 0.
    k = 1.e9 if neighborhood else 0.
    data.update(gap_m=[9.e-6+s-half, 9.e-6+s+half], zero_m=[2.e-8-s-half, 2.e-8-s+half],
                support_m=[s-half, s+half], stiffness_N_m3=[1.e11-k, 1.e11+k])
    for key in ("experiments", "holdouts"):
        for job in data[key].values():
            job["support_weights"] = [[i, 1] for i in (0, 6, 9)]
            if key == "experiments" or not relative:
                job["structure"]["stop_observations"] = {"absolute": [[3, 1]]}
                job["observed_m"] = {"absolute": job["observed_m"]["extension"]}
    if zero_shift_nm is not None:
        data["holdout_zero_shift_m"] = [-zero_shift_nm*1.e-9, zero_shift_nm*1.e-9]
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depth", type=int, default=0)
    parser.add_argument("--relative", action="store_true")
    parser.add_argument("--shifted", action="store_true")
    parser.add_argument("--neighborhood", action="store_true")
    parser.add_argument("--zero-shift-nm", type=float)
    parser.add_argument("--emit", action="store_true")
    args = vars(parser.parse_args())
    emit = args.pop("emit")
    model = case(**args)
    print(json.dumps(model if emit else summary(solve(model)), allow_nan=False))
