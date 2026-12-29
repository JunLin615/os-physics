"""Transfer curved efficiency and wall fractions to an unseen bath."""
import argparse
import json

import numpy as np

from os_physics.tank_checks import solve
from os_physics.tank_law import bath_weights
from .tank_scale import case, observations


def experiment(hidden=False, extra=False):
    data = case()
    data["source"] = "Synthetic calorimeter, independent temperature ODE, intermediate bath"
    data["holdout"]["bath_K"] = 310.
    rates = np.asarray(data["rates_kg_s"])*1.02*1.04**np.asarray(data["drift_shape"])
    weights = bath_weights(data["times_s"], [r["bath_K"] for r in data["training"]],
                           data["holdout"]["bath_K"])
    fit = dict(weights=weights, wall_weights=weights)
    data["efficiency_fit"] = fit
    for name, limits in [("eta", [.65, 1.]), ("share", [.03, .23])]:
        data["bounds"].update({f"{name}_{i}": limits for i in range(6)})
    powers = []
    j = np.arange(16)
    x = (j-7.5)/8
    for run in data["training"]+[data["holdout"]]:
        b = (run["bath_K"]-310.)/10
        # Direct polynomial generator. The interaction vanishes at both training baths.
        ripple = (1-b*b)*(j % 2) if hidden else 0.
        eta = .88+.03*b+.04*x*b-.04*x*x-.10*ripple
        share = .12-.02*b-.02*x+.03*x*x+.05*ripple
        total = run["heater_W"]*eta
        wall = total*share
        powers.append((total, wall))
        truth = observations(rates, run["bath_K"], total-wall, wall)
        run.update(wall_K=truth[1:, 1].tolist(), probe_K=truth[1:, 2].tolist())

    standards, checks = [], []
    n = 0
    for m, (prefix, meter, gain, reference) in enumerate([
            ("", "total", 1.04, 8.), ("wall_", "wall", .94, 1.)]):
        def indication(p, t):
            zero = .16+.002*t if not m else -.06-.001*t
            return gain*p+zero

        data["bounds"][prefix+"meter_gain"] = [.8, 1.2]
        fit["fit_"+prefix+"zero"] = True
        rows, clock, refs = [], [], []
        for i in range(2):
            for k in range(16):
                t = 20*i+k+.5
                rows.append([i, k, indication(powers[i][m][k], t), .02])
                clock.append(t)
        for p, t in [(0., 17.), (reference, 18.)]:
            refs.append([p, indication(p, t), .02])
            standards.append(p)
            clock.append(t)
        fit[prefix+"readings"] = rows
        fit[prefix+"references_W"] = refs
        fit[prefix+"meter_time_s"] = clock
        n += len(rows)+len(refs)
        for k in ([0, 5, 6, 12, 15] if extra else [0, 6, 12, 15]):
            t = 40.5+k
            checks.append([meter, k, None, t, indication(powers[2][m][k], t), .02])
    corr = .7*np.eye(n+len(checks))+.3
    fit["power_correlation"] = corr[:n, :n].tolist()
    return dict(study=data, standards_W=[standards], checks=checks,
                joint_correlation=corr.tolist()), truth


def evaluate(hidden, extra):
    request, truth = experiment(hidden, extra)
    result, = solve(**request)["scenarios"]
    fit = result["fit"]
    row = dict(hidden=hidden, extra=extra, status=fit["status"], rank=fit["rank"],
               parameters=len(fit["parameter_order"]), chi_square=fit["chi_square"])
    if "prediction" not in result:
        return dict(row, termination=fit["termination"], active_bounds=fit["active_bounds"])
    hold = fit["holdout"]
    heat = hold["heat"]
    return dict(row, joint_score=result["prediction"]["joint_score"],
                error_W=result["prediction"]["error_W"],
                wall_rmse_K=hold["wall_rmse_K"], probe_rmse_K=hold["probe_rmse_K"],
                error_J=heat["total_exported_J"]-truth[-1, 3],
                local_std_J=heat["export_loss_covariance_J2"][0][0]**.5)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true", help="emit hidden case with extra checks")
    if parser.parse_args().emit:
        print(json.dumps(experiment(True, True)[0], allow_nan=False))
    else:
        for options in [(False, False), (True, False), (True, True)]:
            print(json.dumps(evaluate(*options), allow_nan=False), flush=True)
