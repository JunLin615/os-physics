"""Keep every lag/clock alternative and test a common acceleration gain on a holdout."""
import argparse
import json
from itertools import product

import numpy as np

from os_physics.project import run
from .base_probes import request


def intersect(gain, prediction, reading, tolerance):
    """Gains mapping a signed, linear prediction into the reading interval."""
    if not np.isfinite([*gain, prediction, reading, tolerance]).all() or tolerance < 0:
        raise ValueError("use finite measurements and nonnegative tolerance")
    if prediction == 0:
        return list(gain) if abs(reading) <= tolerance else None
    lo, hi = sorted(((reading-tolerance)/prediction, (reading+tolerance)/prediction))
    low, high = max(gain[0], lo), min(gain[1], hi)
    return [low, high] if low <= high else None


def study(taus_s, offsets_s, gain, tolerances_m):
    if (len(gain) != 2 or not 0 < gain[0] <= gain[1] < np.inf
            or len(tolerances_m) != 2 or not all(0 <= x < np.inf for x in tolerances_m)
            or not len(taus_s) or not all(0 < x < np.inf for x in taus_s)
            or not len(offsets_s) or not np.isfinite(offsets_s).all()):
        raise ValueError("supply positive gain bounds, two tolerances, lags and clock offsets")
    rows = []
    for tau, offset in product(taus_s, offsets_s):
        tau, offset = float(tau), float(offset)
        case = request()
        probe = case["relative_probes"]["side"]
        # With zero initial displacement, velocity and lag, the predicted
        # means are linear in a gain applied to all base channels.
        probe["readout"] = dict(tau_s=tau, initial_m=0.)
        probe["log"]["clock_offset_s"] = offset
        row = dict(tau_s=tau, offset_s=offset)
        rows.append(row)
        try:
            response = run(case, "base_history")["relative_probes"]["side"]
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
            row.update(status="unresolved", reason=str(exc))
            continue
        observed = response["log"]["readings_m"]
        alternatives = []
        row.update(status="evaluated" if response["candidates"] else "uncovered",
                   readings_m=observed, candidates=alternatives)
        for point in response["candidates"]:
            first, second = point["predicted_m"]
            fit = intersect(gain, first, observed[0], tolerances_m[0])
            result = dict(vertices=point["vertices"], nominal_m=point["predicted_m"],
                          first_gain=fit)
            alternatives.append(result)
            if fit is not None:
                result.update(held_out_residual_m=sorted(second*g-observed[1] for g in fit),
                              joint_gain=intersect(fit, second, observed[1], tolerances_m[1]))
    return dict(gain=gain, tolerances_m=tolerances_m, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--taus-s", type=float, nargs="+", default=[.001, .003, .005, .010])
    parser.add_argument("--offsets-s", type=float, nargs="+", default=[-.001, 0., .001, .002, .003])
    parser.add_argument("--gain", type=float, nargs=2, default=[.95, 1.05])
    parser.add_argument("--tolerances-m", type=float, nargs=2, default=[.5e-6, 3e-6])
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
