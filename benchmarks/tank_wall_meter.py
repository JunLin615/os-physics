"""Measure wall deposition independently in the challenged third bath."""
import argparse
import json

import numpy as np

from os_physics.tank_scale import solve
from .tank_mismatch import challenge


def case(samples=(0, 6, 12), extra_knot=True):
    data, truth = challenge(meter=True, flexible=True)
    fit = data["efficiency_fit"]
    # Heater off after interval 12. Use separate wall shares in the new bath.
    positions = [0, 6, 12] if extra_knot else [0, 12]
    basis = np.column_stack([np.interp(np.arange(16), positions, y)
                             for y in np.eye(len(positions))])
    for i in range(2):
        fit["wall_weights"][i] = np.pad(fit["wall_weights"][i], ((0, 0), (0, len(positions)))).tolist()
    fit["wall_weights"][2] = np.pad(basis, ((0, 0), (2, 0))).tolist()
    data["bounds"].update({f"share_{i+2}": [.03, .23] for i in range(len(positions))})
    u = (np.arange(16)-7.5)/8
    pulse = np.interp(np.arange(16), [0, 6, 12], [0., 1., 0.])
    net = data["holdout"]["heater_W"]*(.9-.07*u-.06*pulse)
    wall = net*(.12-.04*u+.06*pulse)
    fit["wall_readings"] = [[2, i, wall[i], .02] for i in samples]
    data["source"] += ", independent absolute wall heater meter"
    return data, truth


def study():
    for samples, extra in [((0, 12), True), ((0, 6, 12), False), ((0, 6, 12), True)]:
        data, truth = case(samples, extra)
        result = solve(**data)
        row = dict(samples=samples, extra_knot=extra, status=result["status"], rank=result["rank"],
                   parameters=len(result["parameter_order"]), chi_square=result["chi_square"],
                   wall_power_chi_square=result["wall_power_chi_square"])
        if result["status"]=="fitted":
            hold = result["holdout"]
            row.update(error_J=hold["heat"]["total_exported_J"]-truth[-1, 3],
                       wall_rmse_K=hold["wall_rmse_K"], probe_rmse_K=hold["probe_rmse_K"])
        else:
            row.update(active_bounds=result["active_bounds"], termination=result["termination"])
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    for row in ([case()[0]] if parser.parse_args().emit else study()):
        print(json.dumps(row, allow_nan=False), flush=True)
