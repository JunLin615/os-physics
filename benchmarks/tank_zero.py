"""Synthetic common power-meter zero with an optional heater-off reading."""
import json

from .tank_power import case, solve


def request(profile=True, off=False, bias=.16):
    data, rows = case()
    fit = data["efficiency_fit"]
    fit["fit_zero"] = profile
    if off:
        fit["readings"].append([0, 3, 0., .02])
    for reading in fit["readings"]:
        reading[2] += bias
    return data, rows[-1, 3]


if __name__ == "__main__":
    for profile, off in [(False, False), (True, False), (True, True)]:
        data, truth = request(profile, off)
        r = solve(**data)
        row = dict(profile=profile, off=off, status=r["status"], rank=r["rank"],
                   chi_square=r["chi_square"], zero_W=r.get("profiled_zero_W"))
        if r["status"] == "fitted":
            heat = r["holdout"]["heat"]
            row.update(error_J=heat["total_exported_J"]-truth,
                       std_J=heat["export_loss_covariance_J2"][0][0]**.5)
        print(json.dumps(row), flush=True)
