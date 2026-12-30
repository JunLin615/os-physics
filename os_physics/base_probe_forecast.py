"""Condition additional gate predictions on bounded calibration residuals."""
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog

from .base_probe_calibration import _mode_pair, extrema


def _bound(lo, hi, count, target, sign, tolerance, lower, upper):
    """Bound a signed target with any linear combination of calibration errors."""
    goal = lo[:, :, target] if sign > 0 else -hi[:, :, target]
    # Find a useful support over a relaxation allowing any mixture of
    # sensitivity basis functions. Re-evaluate over the actual table box.
    columns = np.concatenate((lo[:, :, :count], -hi[:, :, :count]), axis=2)-tolerance
    matrix = columns.reshape(-1, 2*count)
    scale = max(abs(matrix).max(), abs(goal).max()) or 1.
    result = linprog(np.r_[np.zeros(2*count), -1.],
                     np.column_stack((-matrix/scale, np.ones(len(matrix)))),
                     goal.ravel()/scale, bounds=[(0., None)]*(2*count)+[(None, None)],
                     method="highs")

    def least(rows):
        return min(extrema(row, lower, upper)[0] for row in rows)

    baseline = least(goal)
    if not result.success:
        return baseline
    weights = result.x[:count]-result.x[count:-1]
    combined = (goal + lo[:, :, :count] @ np.maximum(weights, 0.)
                + hi[:, :, :count] @ np.minimum(weights, 0.) - tolerance*abs(weights).sum())
    if not np.isfinite(combined).all():
        return baseline
    return max(baseline, least(combined))


def forecast(table, samples, readings, delays, curvature, fit, tolerance, slide, complete):
    """Enclose further readings without using observations on those gates."""
    if complete and fit["status"] != "bounded":
        return dict(status=fit["status"])
    points = samples[:-1] if slide else samples
    masses = [Fraction(point["fraction"]) for point in points]
    lower, upper = [[m*Fraction(x) for m, x in zip(
        masses, np.asarray(table[key], float).ravel(), strict=True)] for key in ("lower", "upper")]
    values = [_mode_pair(p) if complete else [p["predicted_m"]]*2 for p in samples]
    if any(pair is None for pair in values):
        return dict(status="inconsistent tail bounds")
    low, high = np.asarray(values).transpose(1, 2, 0, 3)
    count = len(readings)
    if slide:
        curvature = curvature[:-1]+curvature[-1]
    cells = []
    for i, floor in enumerate(fit["interval_lower_m"]):
        if floor > tolerance:
            continue
        margin = (delays[i+1]-delays[i])**2*curvature/8

        def sides(values, offset):
            ends = values[i:i+2]
            if slide:
                base = ends[:, :-1]
                ends = np.concatenate((base, base+ends[:, -1:]), axis=0)
            result = ends+offset
            result[:, :, :count] -= readings
            if not np.isfinite(result).all():
                raise ArithmeticError("nonfinite forecast")
            return result

        lo, hi = sides(low, -margin), sides(high, margin)
        ranges = [[sign*_bound(lo, hi, count, j, sign, tolerance, lower, upper)
                   for sign in (1, -1)] for j in range(count, lo.shape[-1])]
        if all(a <= b for a, b in ranges):
            cells.append(dict(index=i, intervals_m=ranges))
    if not cells:
        return dict(status="excluded", cells=[])
    limits = np.array([cell["intervals_m"] for cell in cells])
    return dict(status="conditional", cells=cells,
                intervals_m=np.stack((limits[:, :, 0].min(0), limits[:, :, 1].max(0)), axis=1).tolist())
