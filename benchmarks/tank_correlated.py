"""Power calibration with common noise across two instruments and heater pulses."""
import json

import numpy as np

from os_physics.tank_scale import solve
from .tank_wall_meter import case


def trial(rho, wrong_shape=False):
    data, truth = case(extra_knot=not wrong_shape)
    fit = data["efficiency_fit"]
    # Equicorrelation from a shared standardized random error.
    n = len(fit["readings"])+len(fit["wall_readings"])
    fit["power_correlation"] = ((1-rho)*np.eye(n)+rho).tolist()
    result = solve(**data)
    row = dict(rho=rho, wrong_shape=wrong_shape, status=result["status"], rank=result["rank"],
               power_chi_square=result["joint_power_chi_square"], zero_W=result["profiled_zero_W"])
    if result["status"]=="fitted":
        heat = result["holdout"]["heat"]
        row.update(error_J=heat["total_exported_J"]-truth[-1,3],
                   local_std_J=heat["export_loss_covariance_J2"][0][0]**.5,
                   zero_std_W=result["zero_std_W"])
    else:
        row.update(termination=result["termination"], active_bounds=result["active_bounds"])
    return row


if __name__ == "__main__":
    for wrong in (False, True):
        for rho in (0., .75):
            print(json.dumps(trial(rho, wrong), allow_nan=False), flush=True)
