"""Unknown efficiency knots with synthetic, independently specified power readings."""
import argparse
import json

import numpy as np

from os_physics.tank_scale import solve
from .tank_drift import experiment


def case(knots=2,extra=False):
    data,rows = experiment()
    data["source"] = "synthetic temperature ODE and noiseless deposited power samples"
    # Separate efficiency profiles in training and prediction. Interpolate
    # between knots uniformly spaced on the interval midpoint grid.
    positions = np.linspace(0,15,knots)
    basis = np.column_stack([np.interp(np.arange(16),positions,y) for y in np.eye(knots)])
    weights,readings = [],[]
    for i,run in enumerate(data["training"]+[data["holdout"]]):
        weights.append(np.pad(basis,((0,0),(0,knots) if i<2 else (knots,0))).tolist())
        eta = run.pop("heater_efficiency")
        # Read the first training bath once and two holdout heater pulses.
        for j in ((0,),(),(0,6,12) if extra else (0,12))[i]:
            readings.append([i,j,run["heater_W"][j]*eta[j],.04])
    data["efficiency_fit"] = dict(weights=weights,readings=readings)
    data["bounds"].update({f"eta_{j}":[.65,1.] for j in range(2*knots)})
    return data,rows


def compare():
    for variant,n in (("two_knots",2),("constant",1),("unanchored",2),("three_knots",3),
                      ("extra_meter",3)):
        data,rows = case(n,variant=="extra_meter")
        if variant=="unanchored":
            data["efficiency_fit"]["readings"].pop(0)
        result = solve(**data)
        row = dict(variant=variant,status=result["status"],rank=result["rank"],
                   parameters=len(result["parameter_order"]),chi_square=result["chi_square"],
                   power_chi_square=result["power_chi_square"])
        if result["status"]=="fitted":
            heat = result["holdout"]["heat"]
            row.update(export_error_J=sum(heat["exported_J"])-rows[-1,3],
                       export_std_J=np.sqrt(heat["export_loss_covariance_J2"][0][0]))
        yield row


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",action="store_true")
    print(json.dumps(case()[0] if parser.parse_args().emit else list(compare()),allow_nan=False,indent=2))
