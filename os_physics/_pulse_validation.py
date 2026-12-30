"""Necessary conditions for independent holdout errors and one later baseline shift."""
from fractions import Fraction as Q

from ._pulse_calibration import parse
from .pulse_reference import _number, _outward


def parse_check(spec, held):
    if not held or not isinstance(spec, dict) or set(spec) != {"baseline_drift_J", "readings"}:
        raise ValueError("supply baseline_drift_J and readings for the held-out windows")
    drift = _number(spec["baseline_drift_J"])
    readings = spec["readings"]
    if drift < 0 or not isinstance(readings, dict) or set(readings) != set(held):
        raise ValueError("require nonnegative drift and a reading for each holdout")
    data = {}
    for name, row in readings.items():
        if not isinstance(row, dict) or set(row) != {"value_J_s", "error_J_s", "space_error_J_s"}:
            raise ValueError("holdout readings need value_J_s, error_J_s and space_error_J_s")
        x, r, s = map(_number, (row["value_J_s"], row["error_J_s"], row["space_error_J_s"]))
        if min(r, s) < 0:
            raise ValueError("require nonnegative holdout error radii")
        data[name] = x, r, s
    return drift, data


def check(parsed, calibration, modes, contrasts, fit):
    """Intersect drift intervals without feeding held-out data back into the fit."""
    drift, data = parsed
    if "holdouts" not in fit:
        return dict(status="unavailable")

    identity = dict(gain=[1, 1], baseline_J=[0, 0])
    gain, _, exposure = parse(identity if calibration is None else calibration, data, modes)
    low, high = -drift, drift
    excluded = False

    def examine(weights, prediction):
        nonlocal low, high, excluded
        duration = sum(w*exposure[k] for k, w in weights.items())
        value = sum(w*data[k][0] for k, w in weights.items())
        read = sum(abs(w)*data[k][1] for k, w in weights.items())
        space = gain[1]*sum(abs(w)*data[k][2] for k, w in weights.items())
        a, b = map(Q, prediction["conditional_J_s"])
        # Required interval for duration times the shared drift.
        left, right = value-b-read-space, value-a+read+space
        gap = max(Q(), left-abs(duration)*drift, -right-abs(duration)*drift)
        excluded |= gap > 0
        row = dict(exposure_s=str(duration), reading_J_s=str(value),
                   read_radius_J_s=str(read), scaled_space_radius_J_s=str(space),
                   gap_lower_J_s=_outward((gap, gap))[0], excluded=gap > 0)
        if duration:
            lo, hi = sorted((left/duration, right/duration))
            row["required_drift_J"] = list(_outward((lo, hi)))
            low, high = max(low, lo), min(high, hi)
        return row

    windows = {k: examine({k: Q(1)}, fit["holdouts"][k]) for k in data}
    combined = {k: examine(w, fit["holdout_contrasts"][k]) for k, w in (contrasts or {}).items()}
    result = dict(windows=windows, contrasts=combined, status="excluded")
    if not excluded and low <= high:
        result.update(status="unresolved", possible_drift_J=list(_outward((low, high))))
    elif low > high:
        result["drift_gap_lower_J"] = _outward((low-high, low-high))[0]
    return result
