"""Synthetic heater splitting and meter curvature, with independent temperature data."""
import argparse
import json
from copy import deepcopy

import numpy as np

from os_physics.tank_scale import solve
from .tank_scale import case, observations


def experiment():
    data = case()
    t = np.array(data["drift_shape"])
    shape = t + .5*(t*t-1)
    rates = np.array(data["rates_kg_s"])*1.02*1.04**shape
    data.update(source="synthetic split heater, independent temperature ODE",drift_shape=shape.tolist())
    for j,run in enumerate(data["training"]+[data["holdout"]]):
        u = (t[:-1]+t[1:])/2
        efficiency = .9 + (.07 if j<2 else -.07)*u
        wall_share = .12-.04*u
        net = np.asarray(run["heater_W"])*efficiency
        rows = observations(rates,run["bath_K"],net*(1-wall_share),net*wall_share)
        run.update(heater_efficiency=efficiency.tolist(),wall_share=wall_share.tolist(),
                   wall_K=rows[1:,1].tolist(),probe_K=rows[1:,2].tolist())
    return data,rows


def compare():
    data,rows = experiment()
    for variant in ("specified","linear_drift","constant_efficiency","all_to_liquid","constant_drift"):
        sample = deepcopy(data)
        if variant=="linear_drift":
            sample["drift_shape"] = np.linspace(-1,1,17).tolist()
        if variant=="constant_drift":
            sample["drift_shape"] = [1.]*17
        for run in sample["training"]+[sample["holdout"]]:
            if variant=="constant_efficiency":
                run["heater_efficiency"] = [.9]*16
            if variant=="all_to_liquid":
                run.pop("wall_share")
        fit = solve(**sample)
        result = dict(variant=variant,status=fit["status"],rank=fit["rank"],chi_square=fit["chi_square"])
        if fit["status"]=="fitted":
            hold = fit["holdout"]
            heat = hold["heat"]
            result.update(cp_scale_k=fit["cp_scale_k"],probe_rmse_K=hold["probe_rmse_K"],
                          export_error_J=sum(heat["exported_J"])-rows[-1,3],
                          export_std_J=float(np.sqrt(heat["export_loss_covariance_J2"][0][0])))
        else:
            result["diagnostic"] = fit
        yield result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",action="store_true")
    args = parser.parse_args()
    print(json.dumps(experiment()[0] if args.emit else list(compare()),allow_nan=False,indent=2))
