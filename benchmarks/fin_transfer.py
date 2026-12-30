"""Frozen 50ss1 -> 50ss2 transfer. Read second-run temperatures only with --score."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from .fin_holdout import X, training
from .fin_refit import fast_limit, refit, response

SECOND = "00ed8755ff68178f5a401907fdfc8a8d2ac4b1a6c13f1fa86a58e0af70ffb185"


def predict(clock, train, times):
    fits, fields = {}, {}
    for name, lag in (("primary", 7.5), ("step", 0.)):
        fit = fits[name] = refit(clock, train, 300, lag)
        params = [fit[key] for key in ("power_W", "h_W_m2K", "k_W_mK")]
        fields[name] = response(times, params, 300, lag, X)
    fit = fits["fast"] = fast_limit(clock, train, 300)
    # Unit numerical k for steady profile at fixed ratios, all six sites.
    from .fin_holdout import network
    steady = network(None, [fit["power_over_k_mK"], fit["h_over_k_per_m"], 1.], 300)
    fields["fast"] = -np.expm1(-times[:, None]/fit["lag_s"])*steady
    return fits, fields


def compare(fields, measured):
    results, residuals = {}, {}
    for name, field in fields.items():
        if field.shape != measured.shape or not np.all(np.isfinite(measured)):
            raise ValueError("incomplete second run")
        e = residuals[name] = field-measured
        results[name] = dict(mean_signed_K=e.mean(axis=0).tolist(),
                             rmse_K=np.sqrt((e**2).mean(axis=0)).tolist(),
                             last_K=e[-1].tolist(), pooled_K=np.sqrt(np.mean(e**2)))
    primary = results["primary"]
    wins = {k: bool(primary["pooled_K"] < v["pooled_K"] and
                    np.all(np.array(primary["rmse_K"]) < v["rmse_K"]))
            for k, v in results.items() if k != "primary"}
    return dict(scores=results, wins=wins, passes=all(wins.values())), residuals


def study(first, second, score=False, save=None):
    if hashlib.sha256(second.read_bytes()).hexdigest() != SECOND:
        raise ValueError("expected unmodified v1 Raw_Data/50ss2.csv")
    t, pwm = np.loadtxt(second, delimiter=",", skiprows=1, usecols=(0, 7), unpack=True)
    if len(t) != 4211 or t[0] != 0 or not np.all(np.diff(t) > 0) or not np.all(pwm == 40):
        raise ValueError("unexpected second clock or PWM")
    fits, fields = predict(*training(first), t)
    result = dict(training=fits, rows=len(t), end_s=t[-1])
    arrays = {"prediction_"+key: val for key, val in fields.items()}
    if score:
        observed = np.loadtxt(second, delimiter=",", skiprows=1, usecols=range(1, 7))
        report, errors = compare(fields, observed)
        result.update(report)
        arrays.update({"error_"+key: val for key, val in errors.items()})
    if save:
        labels = ["time_s"]+[f"{key}_TC{i}_K" for key in arrays for i in range(1, 7)]
        with save.open("x") as f:
            np.savetxt(f, np.column_stack([t, *arrays.values()]), delimiter=",",
                       header=",".join(labels), comments="")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--save", type=Path)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
