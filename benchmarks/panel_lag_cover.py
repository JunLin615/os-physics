"""Bound grid and smooth pulse decisions on the same retained lag rectangles."""
import argparse
from fractions import Fraction
from functools import lru_cache
import json
import math

import numpy as np

from benchmarks.panel_layer_null import spectrum as grid_spectrum
from benchmarks.probe_lag_cover import request
from benchmarks.probe_lag_transfer import spectrum, exposure
from os_physics.probe_step import solve


def response(rate, modes):
    @lru_cache(None)
    def value(tau):
        on, off = exposure(rate, tau)
        return float((modes*(on-off)).sum())
    return value, float(abs(modes).sum())


def contrast(cover, grid, smooth, tail, limit):
    if not math.isfinite(limit):
        raise ValueError("finite rise limit required")
    fast = Fraction(.003)-Fraction(.001)/2
    slow = Fraction(.003)+3*Fraction(.001)/2
    rows = []
    for row in cover["leaves"]:
        if row["state"] == "excluded":
            continue
        bands = np.zeros((3, 2))
        for tau, weight, (left, right) in zip((fast, slow), (.75, .25), row["lag_scales"], strict=True):
            if not 0 < left <= right < math.inf:
                raise ValueError("positive ordered scales required")
            lo = math.nextafter(float(tau*Fraction(left)), 0.)
            hi = math.nextafter(float(tau*Fraction(right)), math.inf)
            g = np.array([grid[0](t) for t in (lo, hi)])
            s = np.array([smooth[0](t) for t in (lo, hi)])
            # Interpolate in log lag. Keep each endpoint paired before
            # subtracting. Sum curvature bounds for grid minus continuum.
            radius = (3/8)*math.log1p((hi-lo)/lo)**2*np.array([grid[1], smooth[1], grid[1]+smooth[1]])
            bands += weight*(np.sort([g, s, g-s])+radius[:, None]*[-1, 1])
        bands[1:] += np.array([-tail, tail])
        (g0, g1), (s0, s1), _ = bands
        rows.append(dict(state=row["state"], lag_scales=row["lag_scales"],
                         grid_K=bands[0].tolist(), smooth_K=bands[1].tolist(),
                         shared_K=bands[2].tolist(), independent_K=[float(g0-s1), float(g1-s0)]))
    if not rows:
        return dict(unresolved="no retained lag rectangles")
    def hull(key):
        return [min(r[key][0] for r in rows), max(r[key][1] for r in rows)]
    g0, g1 = hull("grid_K")
    return dict(rows=rows, grid_K=[g0, g1], smooth_K=hull("smooth_K"), shared_K=hull("shared_K"),
                independent_K=hull("independent_K"),
                grid_sign=1 if g0 > limit else -1 if g1 < limit else None)


def study(cover, nx, ny, denominator=64, outer=.75, limit=.4772665, axial=4096, transverse=256):
    rate, coeff, tail = spectrum(denominator, outer, axial, transverse)
    smooth = response(rate, coeff)
    rows = []
    for x in nx:
        for y in ny:
            rate, zones = grid_spectrum(x, y, denominator)
            grid = response(rate, (1-outer)*zones[0]+outer*zones[1])
            rows.append(dict(nx=x, ny=y, **contrast(cover, grid, smooth, tail, limit)))
    return dict(limit_K=limit, depth_m=.01/denominator, outer=outer, smooth_radius_K=tail, grids=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nx", type=int, nargs="+", default=[512, 1024])
    p.add_argument("--ny", type=int, nargs="+", default=[20, 40, 80])
    p.add_argument("--denominator", type=int, default=64)
    p.add_argument("--outer", type=float, default=.75)
    p.add_argument("--limit", type=float, default=.4772665)
    p.add_argument("--levels", type=int, default=6)
    args = vars(p.parse_args())
    print(json.dumps(study(solve(request(args.pop("levels"))), **args), allow_nan=False))
