"""Continuous shared trigger shift for a weighted support reading."""
import argparse
import json

import numpy as np

from os_physics.polynomial_exposure import _basis
from .base_critical import audit


def interval(knots, signal, nominal, weights, offset_s, depth, guard_rad, *, slopes=None, channels=None,
             narrow_slope=None):
    """Enclose extrema of the degree-seven dense interpolant on each shifted step."""
    t, w = np.asarray(nominal, float), np.asarray(weights, float)
    knots = np.asarray(knots, float)
    slopes = np.ones_like(t) if slopes is None else np.asarray(slopes, float)
    if (t.ndim != 1 or t.shape != w.shape or not t.size or not np.isfinite([t, w]).all()
            or not 0 < offset_s < np.inf or not 0 <= guard_rad < np.inf
            or type(depth) is not int or not 0 <= depth <= 20
            or knots.ndim != 1 or knots.size < 2 or not np.isfinite(knots).all()
            or not np.all(np.diff(knots) > 0)
            or slopes.shape != t.shape or not np.isfinite(slopes).all() or np.any(slopes == 0.)
            or np.any(t-offset_s*abs(slopes) < knots[0])
            or np.any(t+offset_s*abs(slopes) > knots[-1])):
        raise ValueError("check samples, weights, trigger range, depth and coefficient guard")
    # Every trigger must stay within a single dense step per offset panel.
    cuts = ((knots[:, None]-t)/slopes).ravel()
    cuts = np.unique(np.r_[-offset_s, cuts[abs(cuts) < offset_s], 0., offset_s])
    nodes = (1-np.cos(np.arange(8)*np.pi/7))/2
    grid = cuts[:-1, None]+np.diff(cuts)[:, None]*nodes
    grid[:, -1] = cuts[1:]
    times = grid[:, :, None]*slopes+t
    narrow = np.any(np.diff(times, axis=1)*np.sign(slopes) <= 0, axis=(1, 2))
    if narrow.any() and (narrow_slope is None or not 0 <= narrow_slope < np.inf):
        raise ValueError("offset panels too narrow for degree-seven evaluation")
    def project(grid):
        if channels is None:
            return np.asarray(signal(grid.ravel())).reshape(grid.shape) @ w
        values = [np.asarray(fn(column.ravel())).reshape(column.shape)
                  for fn, column in zip(channels, np.moveaxis(grid, -1, 0), strict=True)]
        return np.stack(values, axis=-1) @ w

    values = project(times)
    if not np.isfinite(values).all():
        raise ValueError("nonfinite trigger projection")
    # On a collapsed offset panel use only its left endpoint. A bound
    # on |d(signal)/d(offset)| from the full channel projections covers
    # the entire panel. Keep the interpolation failure visible.
    if narrow.any():
        values[narrow] = values[narrow, :1]
        grid[narrow] = grid[narrow, :1]
    coeff = values @ np.linalg.inv(_basis(nodes, 7)).T
    if not np.isfinite(coeff).all():
        raise ValueError("nonfinite Bernstein coefficients")
    # de Casteljau transforms for bisecting only competitive panels.
    from math import comb
    left = np.array([[comb(i, j)*.5**i for j in range(8)] for i in range(8)])
    right = left[::-1, ::-1]
    report = dict(panels=len(coeff), depth=depth, guard_rad=guard_rad)
    # On each panel the derivative is a positive combination of adjacent
    # differences. Continuity across panel boundaries is assumed.
    report["decreasing"] = bool(not narrow.any() and np.all(np.diff(coeff, axis=1) < -2*guard_rad))
    if narrow.any():
        report["narrow_panels"] = int(narrow.sum())
        report["narrow_allowance_rad"] = float(narrow_slope*np.diff(cuts)[narrow].max())
    else:
        report["slope_bound"] = float(np.max(7*(abs(np.diff(coeff, axis=1))+2*guard_rad)
                                               /np.diff(cuts)[:, None]))
    for sign, key in ((1, "maximum"), (-1, "minimum")):
        i = np.unravel_index(np.argmax(sign*values), values.shape)
        best, at = sign*values[i], grid[i]
        bound = best
        if narrow.any():
            bound = max(bound, np.max(sign*values[narrow, 0]+narrow_slope*np.diff(cuts)[narrow]))
        stack = [(a, b, c, depth) for a, b, c in zip(cuts, cuts[1:], sign*coeff)]
        while stack:
            a, b, c, n = stack.pop()
            top = c.max()
            if top <= best:
                continue
            if not n:
                bound = max(bound, top)
                continue
            mid = (a+b)/2
            half = left @ c
            if half[-1] > best:
                best, at = half[-1], mid
            stack.extend(((a, mid, half, n-1), (mid, b, right @ c, n-1)))
        ends = sorted((sign*(best-guard_rad), sign*(max(bound, best)+guard_rad)))
        report[key] = dict(range_rad=list(map(float, ends)), offset_s=float(at),
                           witness_rad=float(sign*best))
    discrete = project(t+np.array([-offset_s, 0., offset_s])[:, None]*slopes)
    report["three_offsets_rad"] = discrete.tolist()
    return report


def study(divisions=1, mass_per_s=216.83874299135, offset_s=.001, depth=10,
          guard_rad=1e-14, weights=(0., 1., 0., -1., 0., 0.)):
    run, knots, signal = trace(divisions, mass_per_s)
    report = interval(knots, signal, run["nominal_s"], weights, offset_s, depth, guard_rad)
    return dict(reference=run, weights=weights, offset_s=offset_s, **report)


def trace(divisions, mass_per_s):
    pieces = []
    run = audit(divisions, mass_per_s=mass_per_s, observe=pieces.append)
    corners = np.asarray(run["corners_s"])
    knots = np.unique(np.concatenate([piece.ts for piece in pieces]))

    def signal(times):
        indices = np.searchsorted(corners[1:-1], times)
        result = np.empty_like(times)
        for i, piece in enumerate(pieces):
            mask = indices == i
            if np.any(mask):
                result[mask] = piece(times[mask])[-1]
        return result

    return run, knots, signal


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--weights", type=float, nargs=6, default=argparse.SUPPRESS)
    parser.add_argument("--divisions", type=int, default=1)
    parser.add_argument("--offset-s", type=float, default=.001)
    parser.add_argument("--depth", type=int, default=10)
    parser.add_argument("--guard-rad", type=float, default=1e-14)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
