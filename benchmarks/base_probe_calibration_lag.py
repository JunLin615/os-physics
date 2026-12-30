"""Joint lag and delay ambiguity in a synthetic one-mode patch calibration."""
import argparse
import json

import numpy as np
from mpmath.ctx_iv import MPIntervalContext

from .base_probe_calibration_root import response, determinant


def interval(x):
    return [float(np.nextafter(float(x.a), -np.inf)), float(np.nextafter(float(x.b), np.inf))]


def band(ctx, tau, cells):
    """Check one closed lag interval for a continuous family of clock roots."""
    x = ctx.mpf(1)/1000

    def value(shift):
        return -determinant(response(ctx, shift, tau))[0]

    if not (value(-x).b < 0 and value(x).a > 0):
        return dict(resolved=False, reason="endpoint signs")
    for j in range(cells):
        times = x*(ctx.mpf([2*j, 2*j+2])/cells-1)
        if determinant(response(ctx, times, tau))[1].b >= 0:
            return dict(resolved=False, reason="derivative")

    def edge(leftmost):
        left, right = -x, x
        for _ in range(20):
            mid = (left+right)/2
            output = value(mid)
            if (output.b < 0 if leftmost else output.a <= 0):
                left = mid
            else:
                right = mid
        return left if leftmost else right

    left, right = edge(True), edge(False)
    shift = left+(right-left)*ctx.mpf([0, 1])
    # Center the two residual coefficients in delay to avoid dependency
    # between each edge and its trigonometric terms.
    rows = response(ctx, shift.mid, tau)
    for row, complete in zip(rows, response(ctx, shift, tau), strict=True):
        for j in range(2):
            row[j] += (shift-shift.mid)*complete[j+2]
    if not rows[0][0].b < 0:
        return dict(resolved=False, reason="gain denominator")
    gain = -rows[0][1]/rows[0][0]
    weight = (gain-ctx.mpf(7)/30)*ctx.mpf(15)/2
    if not (weight.a > 0 and weight.b < 1):
        return dict(resolved=False, reason="shape feasibility")
    third = rows[2][0]*gain+rows[2][1]
    return dict(resolved=True, lag_s=interval(tau), delay_s=interval(shift),
                mean_shape=interval(gain), third_residual_um=interval(third))


def study(bands=8, cells=32):
    if any(type(v) is not int or v < 1 for v in (bands, cells)):
        raise ValueError("positive lag and delay subdivision counts required")
    ctx = MPIntervalContext()
    ctx.dps = 32
    def point(i):
        return (50+ctx.mpf(i)*150/bands)/1000000
    result = [band(ctx, point(i)+(point(i+1)-point(i))*ctx.mpf([0, 1]), cells)
              for i in range(bands)]
    output = dict(bands=bands, cells=cells, rows=result,
                  resolved=all(item["resolved"] for item in result))
    if output["resolved"]:
        for field in ("delay_s", "mean_shape", "third_residual_um"):
            output[field] = [min(row[field][0] for row in result), max(row[field][1] for row in result)]
        output["edges"] = [band(ctx, point(i), cells) for i in (0, bands)]
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bands", type=int, default=8)
    parser.add_argument("--cells", type=int, default=32)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
