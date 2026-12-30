"""Compare a global Ritz patch and sparse Q2 patch at every shared clock delay."""
import argparse
import json

import numpy as np

from .base_probe_patch_clock import envelope
from .base_probe_ritz import problem
from .base_probe_ritz_clock import allowances, histories, ticks
from .base_probe_sparse_patch import study


def durations(offsets, values, tail, margin, threshold):
    """Measure where the signed model difference exceeds a chosen magnitude."""
    # On each interval use the affine interpolant plus/minus a constant radius.
    radius = tail[1:]+margin
    lo = np.minimum(values[:-1], values[1:])
    hi = np.maximum(values[:-1], values[1:])

    def positive(a, b):
        # Strict exceedance. A constant segment exactly at threshold is excluded.
        fraction = np.divide(b, b-a, out=(b > 0).astype(float), where=b > a)
        return np.clip(fraction, 0., 1.)

    def outside(t):
        fraction = positive(lo-t, hi-t)+positive(-hi-t, -lo-t)
        return np.diff(offsets) @ np.where(t < 0., 1., fraction)

    lower = outside(threshold+radius)
    upper = outside(threshold-radius)
    return [float(lower), float(upper)]


def traces(n, p, count, per_ms):
    q = study(n, count, check_cut=True, per_ms=per_ms)
    offsets = np.asarray(q["offsets_s"])
    data = problem(p, (.07, .09, .05, .07), (0., 0.))
    ritz, error = ritz_grid(data, offsets, per_ms, data[-1])
    return q, offsets, ritz, error


def ritz_grid(data, offsets, per_ms, tau):
    meta, square, projection, force, times, decay, _ = data
    dt = .001/per_ms
    area = histories(square, projection, force, times, decay, tau, [len(square)], dt)[:, 0]
    windows = ticks(meta["windows_s"], dt)
    delay = ticks(offsets, dt)
    if not np.array_equal(delay, np.arange(-windows.min(), len(area)-windows.max())):
        raise ValueError("clock ranges differ")
    widths = np.diff(windows)[:, 0]*dt
    samples = area[windows+delay[:, None, None]]
    ritz = np.diff(samples, axis=2)[:, :, 0]/widths
    error = allowances(square, projection, force, widths, dt).sum(axis=1)
    return ritz, error


def compare(n, p, count=128, per_ms=100, threshold_m=1e-7):
    if not 0 <= threshold_m < np.inf:
        raise ValueError("finite nonnegative threshold required")
    q, offsets, ritz, error = traces(n, p, count, per_ms)
    delta = ritz-np.array(q["corrected_m"])
    bound = np.array(q["window_bound_m"])
    margin = error+q["interpolation_m"]
    result = dict(n=n, p=p, count=count, per_ms=per_ms, threshold_m=threshold_m,
                  offsets_s=offsets[[0, -1]].tolist(), cut_check=q["cut_check"])
    for name, pair in (("first", [1, 0]), ("second", [0, 1]), ("second_minus_first", [-1, 1])):
        values = delta @ pair
        tail = bound @ np.abs(pair)
        error = margin @ np.abs(pair)
        result[name] = envelope(offsets, values, tail, error)
        result[name]["absolute_exceedance_s"] = durations(offsets, values, tail, error, threshold_m)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--p", type=int, default=5)
    parser.add_argument("--count", type=int, default=128)
    parser.add_argument("--per-ms", type=int, default=100)
    parser.add_argument("--threshold-m", type=float, default=1e-7)
    args = vars(parser.parse_args())
    try:
        result = compare(**args)
    except (ValueError, ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
        result = dict(args, unresolved=str(exc))
    print(json.dumps(result, allow_nan=False))
