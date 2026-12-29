"""Withheld pulse shape errors invisible to two deposited-power readings."""
import argparse
import json

import numpy as np

from os_physics.tank_scale import solve
from .tank_scale import observations
from .tank_split import case


def challenge(eta_peak=-.06, share_peak=.06, meter=False, flexible=False):
    """Only the test bath changes. Sample j=6 optionally, with 0.16 W shared bias."""
    data, _ = case()
    run = data["holdout"]
    u = (np.arange(16)-7.5)/8
    pulse = np.interp(np.arange(16), [0, 6, 12], [0., 1., 0.])
    eta = .9-.07*u+eta_peak*pulse
    share = .12-.04*u+share_peak*pulse
    fractions = np.r_[eta, share]
    if not np.isfinite(fractions).all() or fractions.min()<0 or fractions.max()>1:
        raise ValueError("physical pulse fractions required")
    deposited = run["heater_W"]*eta
    rates = np.array(data["rates_kg_s"])*1.02*1.04**np.array(data["drift_shape"])
    truth = observations(rates, run["bath_K"], deposited*(1-share), deposited*share)
    run.update(wall_K=truth[1:, 1].tolist(), probe_K=truth[1:, 2].tolist())
    data["source"] = "Synthetic independent temperature ODE, withheld pulse shape"
    fit = data["efficiency_fit"]
    if meter:
        fit["readings"].append([2, 6, deposited[6]+.16, .04])
    if flexible:
        # Fitted tent ends at 15, intentionally missing the true return at 12.
        for i, weights in enumerate(fit["weights"]):
            w = np.pad(np.array(weights), ((0, 0), (0, 1)))
            if i == 2:
                w[:, 2:] = np.column_stack([np.interp(np.arange(16), [0, 6, 15], y)
                                            for y in np.eye(3)])
            fit["weights"][i] = w.tolist()
        data["bounds"]["eta_4"] = [.65, 1.]
    return data, truth


def evaluate(**options):
    data, truth = challenge(**options)
    fit = solve(**data)
    row = dict(options=options, status=fit["status"], rank=fit["rank"],
               parameters=len(fit["parameter_order"]), chi_square=fit["chi_square"],
               power_chi_square=fit["power_chi_square"])
    if fit["status"] != "fitted":
        return dict(row, active_bounds=fit["active_bounds"], termination=fit["termination"])
    hold = fit["holdout"]
    heat = hold["heat"]
    return dict(row, error_J=heat["total_exported_J"]-truth[-1, 3],
                local_std_J=heat["export_loss_covariance_J2"][0][0]**.5,
                wall_rmse_K=hold["wall_rmse_K"], probe_rmse_K=hold["probe_rmse_K"])


def study():
    for eta in (0., -.06):
        for share in (0., .06):
            yield evaluate(eta_peak=eta, share_peak=share)
    for meter, flexible in [(True, False), (False, True), (True, True)]:
        yield evaluate(meter=meter, flexible=flexible)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    for row in ([challenge()[0]] if args.emit else study()):
        print(json.dumps(row, allow_nan=False), flush=True)
