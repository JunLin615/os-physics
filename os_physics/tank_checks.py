"""Refit power-standard scenarios and predict held meter checks."""
from copy import deepcopy
import json
import sys

import numpy as np

from .tank_scale import solve as calibrate, _meter_root


def _predict(data, result, checks, root):
    fit = data["efficiency_fit"]
    params = result["parameters"]
    if "joint_factor" in result:
        order = result["joint_order"]
        factor = np.array(result["joint_factor"])
    else:
        order = ["log_"+k for k in result["parameter_order"]]
        factor = np.linalg.cholesky(result["log_covariance"])
    tangent = np.zeros((len(checks), len(order)))
    predicted = []
    for row, (meter, interval, power, t, _, _) in enumerate(checks):
        prefix = "wall_" if meter == "wall" else ""
        gain = params.get(prefix+"meter_gain", 1.)
        if interval is not None:
            eta = result["efficiency"][-1][interval]
            electrical = data["holdout"]["heater_W"][interval]
            share = result["wall_share"][-1][interval] if prefix else 1.
            power = electrical*eta*share
            for key, name, scale in [("weights", "eta_", share),
                                     ("wall_weights", "share_", eta)]:
                if key == "wall_weights" and not prefix:
                    continue
                weights = np.asarray(fit[key][-1][interval], float)
                for i, w in enumerate(weights/weights.sum()):
                    knot = name+str(i)
                    tangent[row, order.index("log_"+knot)] = gain*electrical*scale*w*params[knot]
        value = gain*power
        name = "log_"+prefix+"meter_gain"
        if name in order:
            tangent[row, order.index(name)] = value
        terms = {"zero_W": 1., "drift_W_s": t}
        for i, knot in enumerate(fit.get(prefix+"drift_breaks_s", [])):
            terms[f"drift_change_{i}_W_s"] = max(t-knot, 0.)
        for key, coefficient in terms.items():
            name = prefix+key
            if name in order:
                value += result["profiled_"+name]*coefficient
                tangent[row, order.index(name)] = coefficient
        predicted.append(float(value))
    error = np.asarray(predicted)-[row[4] for row in checks]
    delta = tangent@factor
    sigma = np.array([row[5] for row in checks])
    cov = delta@delta.T
    if root is None:
        cov += np.diag(sigma**2)
    else:
        # The shared part of each held error acts on the same whitened
        # innovations as the fitted log parameters and baseline coefficients.
        held = sigma[:, None]*root[-len(checks):]
        shared = held[:, :-len(checks)]
        cross = tangent @ np.asarray(result["power_response"]) @ shared.T
        cov += held@held.T-cross-cross.T
        cov = (cov+cov.T)/2
    z = np.linalg.solve(np.linalg.cholesky(cov), error)
    return dict(predicted_W=predicted, error_W=error.tolist(), covariance_W2=cov.tolist(),
                joint_score=float(z@z))


def solve(*, study, standards_W, checks, joint_correlation=None):
    """Each scenario replaces all reference inputs, total followed by wall."""
    fit = study["efficiency_fit"]
    count = sum(len(fit.get(key, [])) for key in ("references_W", "wall_references_W"))
    refs = np.asarray(standards_W, float)
    if (not count or refs.ndim != 2 or not len(refs) or refs.shape[1] != count
            or not np.isfinite(refs).all() or np.any(refs < 0)):
        raise ValueError("standards_W needs nonnegative finite powers for all standards per scenario")
    if not checks:
        raise ValueError("provide independent power checks")
    for meter, interval, power, time, value, sigma in checks:
        if (meter not in ("total", "wall") or not np.isfinite([time, value, sigma]).all()
                or sigma <= 0):
            raise ValueError("provide meter, finite time and indication, positive sigma")
        if interval is None:
            if power is None or not np.isfinite(power) or power < 0:
                raise ValueError("provide nonnegative independent check power")
        elif (type(interval) is not int or not 0 <= interval < len(study["holdout"]["heater_W"])
              or power is not None or (meter == "wall" and "wall_weights" not in fit)):
            raise ValueError("use a valid holdout interval, null power and fitted shares for wall")
    root = None
    if joint_correlation is not None:
        n = count+len(fit["readings"])+len(fit.get("wall_readings", []))
        root = _meter_root(joint_correlation, n+len(checks))
        if not np.allclose(np.asarray(joint_correlation)[:n,:n],
                           fit.get("power_correlation", np.eye(n)), rtol=0, atol=1e-12):
            raise ValueError("training block must match power_correlation")
    scenarios = []
    for powers in refs:
        data = deepcopy(study)
        inputs = iter(powers.tolist())
        for key in ("references_W", "wall_references_W"):
            if key in fit:
                data["efficiency_fit"][key] = [[next(inputs), y, s] for _, y, s in fit[key]]
        result = calibrate(**dict(data, return_power_response=root is not None))
        row = dict(standards_W=powers.tolist(), fit=result)
        if result["status"] == "fitted":
            row["prediction"] = _predict(data, result, checks, root)
        scenarios.append(row)
    return dict(source=study["source"], checks=checks, scenarios=scenarios)


if __name__ == "__main__":
    try:
        print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
    except (ValueError, KeyError, TypeError) as exc:
        sys.exit(f"invalid power check: {exc}")
