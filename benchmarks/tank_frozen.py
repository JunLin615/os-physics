"""Freeze optimizer coordinates for a synthetic constant-cadence tank holdout."""
import argparse
import json
from pathlib import Path

import numpy as np

from benchmarks.replay_zero import balance
from benchmarks.tank_scale import observations
from os_physics._fluid import Fluid
from os_physics._tank_wall import _history
from os_physics.project import loads
from os_physics.tank_scale import solve


def replay(case, x):
    """Reuse the production enthalpy ODE with no optimizer or exp/log round trip."""
    t = np.asarray(case["times_s"], float)
    rates = np.asarray(case["rates_kg_s"], float)
    shape = np.asarray(case["drift_shape"], float)
    table = Fluid(**case["fluid"])
    hold = case["holdout"]
    power = np.asarray(hold["heater_W"], float)
    x = np.asarray(x, float)
    if (x.shape != (7,) or not np.isfinite(x).all()
            or set(hold) != {"bath_K", "heater_W", "wall_K", "probe_K"}
            or case["initial_K"] != 310 or case["inlet_K"] != [300., 320.]
            or not np.array_equal(t, np.arange(17))
            or table.t.tolist() != [290., 330.]
            or list(table.summary["cp_J_kgK"]) != [900., 1300.]):
        raise ValueError("requires the two-inlet replay_all tank and seven log coordinates")
    audit = dict(samples=t)
    h = table.enthalpy(case["inlet_K"])
    liquid, pred, _, _ = _history(t, [(t,r) for r in rates], h, table, 310.,
        np.array([1.,1.,0.,0.]), x, audit=audit, drift=shape, heater=power,
        wall_heater=np.zeros_like(power),
        bath=dict(temperature_K=hold["bath_K"], conductance_W_K=np.exp(x[4])))
    keys = ("exported_J", "bath_loss_J", "liquid_storage_J", "wall_storage_J", "imbalance_J")
    heat = {key: (np.exp(x[6])*audit[key]).tolist() for key in keys}
    heat["heater_J"] = power.tolist()
    return dict(heat=heat, fluid_K=liquid.tolist(), wall_K=pred[:,0].tolist(),
                probe_K=pred[:,1].tolist())


def check(case, frozen=None):
    result = solve(**case, return_log_parameters=True)
    if result["status"] != "fitted":
        raise ValueError("unresolved calibration")
    current = result["log_parameters"]
    if frozen is not None and (case != frozen["case"] or
                               frozen["parameter_order"] != result["parameter_order"]):
        raise ValueError("freeze requires identical case and parameter order")
    fixed = current if frozen is None else frozen["log_parameters"]
    hold = replay(case, fixed)
    # Independent temperature-coordinate solution at the generation parameters.
    rates = np.array(case["rates_kg_s"])*1.02*1.04**np.array(case["drift_shape"])
    truth = observations(rates, case["holdout"]["bath_K"], case["holdout"]["heater_W"])
    def compare(row):
        heat = row["heat"]
        return dict(balance=balance(heat, 14), exported_J=sum(heat["exported_J"]),
                    export_error_J=sum(heat["exported_J"])-float(truth[-1,3]),
                    peak_fluid_error_K=float(max(abs(row["fluid_K"]-truth[1:,0]))))
    return dict(case=case, log_parameters=current, frozen_log_parameters=fixed,
                parameter_order=result["parameter_order"], refitted=compare(result["holdout"]),
                frozen=compare(hold))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("--freeze", type=Path)
    args = parser.parse_args()
    case = loads(args.project.read_text())["case"]
    seed = loads(args.freeze.read_text()) if args.freeze else None
    print(json.dumps(check(case, seed), allow_nan=False))
