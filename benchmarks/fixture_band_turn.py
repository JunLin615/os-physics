"""Seek reversals of a bracketed compliance peak as bulk damping changes."""
import argparse
import json

import numpy as np
from scipy.optimize import brentq

from .fixture_band import fixture_patch, scan


def turns(field, drive, frequencies, scales, alpha, beta):
    """Find derivative sign changes without extrapolating past a failed scan."""
    grid = np.asarray(scales, float)
    if (grid.ndim != 1 or len(grid) < 2 or not np.isfinite(grid).all() or grid[0] <= 0
            or not (np.diff(grid) > 0).all() or not 0 < beta < np.inf):
        raise ValueError("positive increasing scales and positive reference beta required")
    runs = {}

    def derivative(scale):
        if scale not in runs:
            trial = scan(field, drive, frequencies, alpha, scale*beta)
            runs[scale] = trial
            peak = trial.get("largest_candidate", {})
            if (len(trial["extrema"]) == 1 and "stationary_shift_Hz_per_beta_scale" in peak
                    and peak["squared_curvature_m2_N2_Hz2"] < 0):
                # Convert the derivative per local multiplier to that per
                # multiplier of the reference coefficient.
                trial["slope_Hz"] = peak["stationary_shift_Hz_per_beta_scale"]/scale
        if "slope_Hz" not in runs[scale]:
            raise ArithmeticError("need one resolved interior maximum")
        return runs[scale]["slope_Hz"]

    failed, candidates = [], []
    for s in grid:
        try:
            if derivative(s) == 0:
                candidates.append(s)
        except ArithmeticError as exc:
            failed.append(dict(scale=s, unresolved=str(exc)))
    for lo, hi in zip(grid, grid[1:]):
        if any("slope_Hz" not in runs[s] for s in (lo, hi)):
            continue
        if np.sign(derivative(lo))*np.sign(derivative(hi)) < 0:
            try:
                candidates.append(brentq(derivative, lo, hi, xtol=1.e-6))
            except (ValueError, RuntimeError, ArithmeticError) as exc:
                failed.append(dict(interval=[lo, hi], unresolved=str(exc)))
    return dict(reference_beta_s=beta, samples=grid.tolist(), candidate_scales=candidates,
                failed=failed, scans=[dict(runs[s], scale=s) for s in sorted(runs)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scales", nargs="+", type=float, default=[.5, .75, 1.])
    args = p.parse_args()
    for factor, bracket in [(1, [21000., 21500.]), (2, [20000., 20500.])]:
        data, field, drive = fixture_patch(factor)
        if field is not None:
            data.update(turns(field, drive, bracket, args.scales, 635.18, 1.02558e-6))
        print(json.dumps(data, allow_nan=False), flush=True)
