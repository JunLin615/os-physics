"""Shared affine clock for translated, calibrated multi-channel probes."""
from itertools import product

import numpy as np

from .base_probe_cap import _support


def rate_fit(rates, models, complete, traces, candidates, angles, rotations,
             observed, effects, shifts, times, indices, vertices, areas, cap, radius_mm):
    """Bound one dual projection over every corner of a clock and angle cell."""
    theta = np.array([0.]) if angles is None else angles
    channels = models[0][1] is not None
    rows = {}
    for i, (native, rotated) in enumerate(models):
        main = traces(*zip(*native, strict=True), complete)
        if main is None:
            return dict(status="inconsistent tail bounds")
        bounds, bending = main
        if channels:
            other = traces(*zip(*rotated, strict=True), complete)
            if other is None:
                return dict(status="inconsistent tail bounds")
            side, transverse = other
            bending = np.hypot(bending, transverse)
            angle_curve = np.hypot(abs(bounds).max(0), abs(side).max(0))*1.e9
        else:
            angle_curve = np.linalg.norm(observed, axis=1)*1.e9+np.linalg.norm(effects, axis=2).sum(0)
        for j, angle in enumerate(theta):
            target, response = rotations[j] if rotations else (observed, effects)
            prediction = bounds
            if channels:
                c, s = np.cos(angle), np.sin(angle)
                prediction = c*(bounds if c >= 0 else bounds[::-1])+s*(side if s >= 0 else side[::-1])
            low, high = (prediction-target)*1.e9
            if not np.isfinite((low, high)).all() or not np.isfinite(bending).all():
                raise ArithmeticError("nonfinite rate residual or curvature")
            rows[i, j] = low, high, response, bending, angle_curve, candidates(low, high, response)

    ids = np.arange(indices.size).reshape(indices.shape)
    boxes = np.zeros((len(rates)-1, max(1, len(theta)-1), len(shifts)-1))
    for i, j, k in np.ndindex(boxes.shape):
        orientations = (j,) if angles is None else (j, j+1)
        corners = list(product((i, i+1), orientations, (k, k+1)))
        # Mean of y((1+r)t+d). Integration by parts gives a second
        # rate derivative bound b² times the translation curvature bound
        # computed at the shortest gate. Also valid for initial memory.
        delta = (rates[i+1]-rates[i])*1.e-6
        chord = ((shifts[k+1]-shifts[k])**2+(times*delta)**2)/8
        curve = np.maximum(rows[i, j][3], rows[i+1, j][3])*chord[None, :, None]
        angle = 0. if angles is None else (theta[j+1]-theta[j])**2/8
        for a, b, c in corners:
            dual, tilt = rows[a, b][-1][c][-2:]
            allowance = np.einsum("vgi,gi->v", curve, abs(dual))
            floor = np.inf
            for r, t, d in corners:
                low, high, response, _, angular, _ = rows[r, t]
                residual = np.where(dual < 0, high[d], low[d])
                values = np.einsum("vgi,gi->v", residual, dual)-allowance
                if channels:
                    values -= angle*np.einsum("vgi,gi->v", angular[d], abs(dual))
                else:
                    values -= angle*(np.linalg.norm(dual, axis=1) @ angular)
                field = values[indices]
                if radius_mm is not None:
                    field += vertices @ tilt-radius_mm*np.linalg.norm(tilt)
                penalty = abs(np.einsum("gi,ngi->n", dual, response)).sum()
                floor = min(floor, _support(field.ravel(), ids, areas, cap)-penalty)
            boxes[i, j, k] = max(boxes[i, j, k], floor)
    trial, i, j, k = min(((trial, i, j, k) for (i, j), row in rows.items()
                          for k, trial in enumerate(row[-1])), key=lambda item: item[0][0])
    detail = dict(rate_ppm=float(rates[i]), rate_delay_lower_m=(boxes.min(1)*1.e-9).tolist())
    if angles is not None:
        detail.update(rotation_rad=float(theta[j]), rotation_delay_lower_m=(boxes.min(0)*1.e-9).tolist(),
                      rate_rotation_delay_lower_m=(boxes*1.e-9).tolist())
    if channels:
        detail["residual_frame"] = "channels"
    return trial, k, boxes.min((0, 1)), detail
