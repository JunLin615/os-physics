"""Do heater-off readings separate two meter baselines from the wall share?"""
import argparse
import json

import numpy as np

from os_physics.tank_scale import solve
from .tank_wall_meter import case


def experiment(off=2, drift=True, extra_knot=True):
    data, truth = case(extra_knot=extra_knot)
    data["source"] = "Synthetic independent temperature ODE, two drifting deposition meters"
    fit = data["efficiency_fit"]
    fit["fit_wall_zero"] = True
    fit["readings"].append([2, 15, .16, .02])
    fit["wall_readings"].extend([[0, 3, 0., .02], [2, 15, 0., .02]][:off])
    # Each 16 s bath starts 20 s after the previous one. Record interval centers.
    for prefix, zero, slope in [("", 0., .002), ("wall_", -.06, -.001)]:
        rows = fit[prefix+"readings"]
        time = [20*i+j+.5 for i,j,_,_ in rows]
        for row,t in zip(rows,time):
            row[2] += zero+slope*t  # total already includes +0.16 W
        if drift:
            fit[prefix+"meter_time_s"] = time
    n = len(fit["readings"])+len(fit["wall_readings"])
    fit["power_correlation"] = (.7*np.eye(n)+.3).tolist()
    return data, truth


def study():
    for off,drift in [(0,True),(1,True),(2,True),(2,False)]:
        data, truth = experiment(off,drift)
        result = solve(**data)
        row = dict(wall_off=off,drift=drift,status=result["status"],rank=result["rank"],
                   chi_square=result["joint_power_chi_square"])
        if result["status"]=="fitted":
            heat = result["holdout"]["heat"]
            row.update(error_J=heat["total_exported_J"]-truth[-1,3],
                       local_std_J=heat["export_loss_covariance_J2"][0][0]**.5,
                       baseline={k:result["profiled_"+k] for k in result["baseline_order"]})
        else:
            row.update(termination=result["termination"],active_bounds=result["active_bounds"])
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    for row in ([experiment()[0]] if parser.parse_args().emit else study()):
        print(json.dumps(row,allow_nan=False),flush=True)
