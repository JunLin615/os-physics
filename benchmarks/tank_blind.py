"""Hold every third-bath indication out, including heater-off observations."""
import json

import numpy as np

from os_physics.tank_checks import solve
from .tank_references import case


def experiment(shared=False, extra_zero=False):
    data, truth = case()
    fit = data["efficiency_fit"]
    checks, standards = [], []
    for prefix, meter, zero in [("", "total", .16+.002*55.5-.003*30.5),
                                ("wall_", "wall", -.06-.001*55.5+.004*30.5)]:
        times = fit[prefix+"meter_time_s"]
        rows = fit[prefix+"readings"]
        keep, clock = [], []
        for row, time in zip(rows, times):
            run, interval, value, sigma = row
            if run == 2:
                checks.append([meter, interval, None, time, value, sigma])
            else:
                keep.append(row)
                clock.append(time)
        clock.extend(times[len(rows):])
        refs = fit[prefix+"references_W"]
        if extra_zero:
            # Separate zero-input calibration at 50 s, outside the bath experiment.
            refs.append([0., zero-5.5*(-.001 if not prefix else .003), .02])
            clock.append(50.)
        standards.extend(row[0] for row in refs)
        fit[prefix+"readings"] = keep
        fit[prefix+"meter_time_s"] = clock
    if shared:
        # Impose common linear efficiency and wall fractions across all three baths.
        for key, name in [("weights", "eta"), ("wall_weights", "share")]:
            basis = np.asarray(fit[key][0])[:, :2].tolist()
            fit[key] = [basis]*3
            for i in range(2,5):
                del data["bounds"][name+"_"+str(i)]
    n = len(standards)+len(fit["readings"])+len(fit["wall_readings"])
    corr = .7*np.eye(n+len(checks))+.3
    fit["power_correlation"] = corr[:n,:n].tolist()
    return dict(study=data, checks=checks, standards_W=[standards],
                joint_correlation=corr.tolist()), truth


def study():
    for shared, extra_zero in [(False,True),(True,False),(True,True)]:
        request, truth = experiment(shared, extra_zero)
        result, = solve(**request)["scenarios"]
        fit = result["fit"]
        row = dict(shared=shared, extra_zero=extra_zero, rank=fit["rank"],
                   parameters=len(fit["parameter_order"]), status=fit["status"],
                   chi_square=fit["chi_square"])
        if "prediction" in result:
            heat = fit["holdout"]["heat"]
            row.update(error_J=heat["total_exported_J"]-truth[-1,3],
                       local_std_J=heat["export_loss_covariance_J2"][0][0]**.5,
                       joint_score=result["prediction"]["joint_score"],
                       error_W=result["prediction"]["error_W"])
        else:
            row.update(termination=fit["termination"], active_bounds=fit["active_bounds"])
        yield row


if __name__ == "__main__":
    for result in study():
        print(json.dumps(result, allow_nan=False), flush=True)
