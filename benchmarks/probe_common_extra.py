"""Shared affine calibration clock, then one extra synthetic pulse window."""
import argparse
from fractions import Fraction as F
from itertools import product
import json
import math

from os_physics.panel_partition import _range
from os_physics.probe_step import _window_shapes, shifted
from .probe_lag_box import request
from .probe_supplement import vertices


def responses(case, scale, shifts, rates):
    opts = case["options"]
    pulse, = opts["companions"]
    for record, physics, extra in ((case["record"], opts, False), (pulse["record"], pulse, True)):
        windows = shifted(record, *shifts, rates=rates)["windows_s"]
        if extra:
            nominal = dict(windows_s=[[[.018]*2, [.00025]*2]])
            windows.extend(shifted(nominal, *shifts, rates=rates)["windows_s"])
        shapes = _window_shapes(windows, .003, .001, .75, physics["rise_s"],
                                physics["initial_fractions"], physics.get("pulse_s"),
                                [[1., 1.], [scale]*2])[0]
        yield record, shapes


def fits(case, scale, shifts, rates, gain, zero, error, inner):
    # Inner polygons satisfy both endpoints. Outer polygons are necessary.
    rise = None
    for record, shapes in responses(case, scale, shifts, rates):
        old = shapes[:len(record["samples_K"])]
        try:
            polygon = vertices(record["samples_K"], [(b, a) for a, b in old] if inner else old,
                               record["error_K"])
        except ValueError:
            # An empty or unbounded polygon alone is not a separation proof.
            return None
        if rise is None:
            rise = next(((str(x), str(y)) for x, y in polygon if x > 0), None)
            if rise is None:
                return None
    lo, hi = map(F, shapes[-1])
    if inner:
        # Each endpoint witness must cover the entire response interval.
        polygon = [(x, y) for x, y in polygon
                   if x > 0 and x*(1+gain)*(hi-lo) <= 2*error]
        lo, hi = hi, lo
    # New gain multiplies only the signal above the baseline.
    points = [(x*(1+g)*v+y+z+e, x, y, x*g, z)
              for x, y in polygon for g in (-gain, gain)
              for z, e, v in ((-zero, -error, lo), (zero, error, hi))]
    if not points:
        return None
    low, high = min(points[::2]), max(points[1::2])
    if low[0] > high[0]:
        return None
    return low, high, rise


def interpolate(point, target):
    t, rate, (low, high, rise) = point
    w = (target-low[0])/(high[0]-low[0]) if high[0] != low[0] else F(0)
    x, y, dx, z = [a+w*(b-a) for a, b in zip(low[1:5], high[1:5], strict=True)]
    return dict(shift_s=str(t), rate=str(rate), rise=rise, pulse=[str(x), str(y)],
                gain_change=str(dx/x), zero_change_K=str(z))


def study(shift_s=0., rate_ppm=0., gain_ppm=0., zero_K=0., error_K=.00008, shift_cells=1):
    if (not all(0 <= x < math.inf for x in (shift_s, rate_ppm, gain_ppm, zero_K, error_K))
            or max(gain_ppm, rate_ppm) >= 1e6):
        raise ValueError("nonnegative budgets and positive rates and gains required")
    if type(shift_cells) is not int or shift_cells < 1:
        raise ValueError("positive number of shift cells required")
    case = request()
    scales = [.9990625, 1.0009375]
    t, r = F(shift_s), F(rate_ppm)/10**6
    budgets = F(gain_ppm)/10**6, F(zero_K), F(error_K)
    result = dict(scales=scales, shift_s=shift_s, rate_ppm=rate_ppm, gain_ppm=gain_ppm,
                  zero_K=zero_K, error_K=error_K, status="unresolved")
    result["shift_cells"] = shift_cells
    knots = [-t+2*t*i/shift_cells for i in range(shift_cells+1)]
    outer = []
    for s in scales:
        cells = [fits(case, s, (a, b), (1-r, 1+r), *budgets, False)
                 for a, b in zip(knots, knots[1:])]
        if not all(cells):
            return result
        outer.append((min(c[0] for c in cells), max(c[1] for c in cells), None))
    if all(outer):
        (a, b, _), (c, d, _) = outer
        gap = max(c[0]-b[0], a[0]-d[0])
        result.update(gap_K=_range([gap]))
        if gap > 0:
            return dict(result, status="separated")
    candidates = []
    for scale in scales:
        points = []
        for u, v in product(sorted({*knots, F(0)}), sorted({1-r, F(1), 1+r})):
            inner = fits(case, scale, (u, u), (v, v), *budgets, True)
            if inner:
                points.append((u, v, inner))
        candidates.append(points)
    for p, q in product(*candidates):
        left = max(p[2][0][0], q[2][0][0])
        right = min(p[2][1][0], q[2][1][0])
        if left <= right:
            target = (left+right)/2
            return dict(result, status="ambiguous", reading_K=str(target),
                        witnesses=[interpolate(point, target) for point in (p, q)])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shift-cells", type=int, default=1)
    for key in ("shift_s", "rate_ppm", "gain_ppm", "zero_K", "error_K"):
        parser.add_argument("--"+key.replace("_", "-"), type=float,
                            default=.00008 if key == "error_K" else 0.)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
