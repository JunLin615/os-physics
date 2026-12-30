"""High-precision time check for shared-clock Q2 patch means and static corrections."""
import argparse
import json

from mpmath import mp
import numpy as np

from .base_probe_ritz_clock import histories, ticks
from .base_probe_ritz_time import reference
from .base_probe_sparse_patch import study


def correction(ctx, windows, times, tau, read, static, lagged):
    """Convolve each causal static slope and intercept with the lag."""
    lag = ctx.mpf(tau)
    indices = np.flatnonzero(read)

    def project(A):
        return [ctx.fdot((ctx.mpf(read[j]), ctx.mpf(col[j])) for j in indices) for col in A.T]

    coeff = list(zip(map(ctx.mpf, times[:-1]), project(static), project(lagged), strict=True))

    def area(t):
        values = []
        for knot, x, y in coeff:
            h = t-knot
            if h > 0:
                # Integral of x*t-y after first-order filtering.
                s = h+lag*ctx.expm1(-h/lag)
                values.append(x*h*h/2-(x*lag+y)*s)
        return ctx.fsum(values)

    for start, end in windows:
        a, b = ctx.mpf(start), ctx.mpf(end)
        if b <= a:
            raise ValueError("nonpositive window")
        yield (area(b)-area(a))/(b-a)


def check(n=4, count=128, digits=40, per_ms=100, offset=.03707,
          shifts=(-.02, 0., .02), endpoint=0.):
    if type(digits) is not int or digits < 20 or type(per_ms) is not int or per_ms < 1:
        raise ValueError("need at least 20 digits and positive integer clock density")
    if not np.isfinite(endpoint):
        raise ValueError("finite endpoint shift required")
    ctx = mp.clone()
    ctx.dps = digits

    def compare(square, projection, force, times, decay, tau, windows, means, extra,
                read, static, lagged):
        pairs = windows.reshape(-1, 2)
        modal = reference(square, projection, force, times, tau, windows.ravel(), digits)
        tail = list(correction(ctx, pairs, times, tau, read, static, lagged))
        dt = .001/per_ms
        rows = []
        for pair, exact, static_ref, y, z in zip(
                pairs, modal, tail, means.ravel(), extra.ravel(), strict=True):
            value = exact+static_ref
            rows.append(dict(window_s=pair.tolist(), reference_m=str(value),
                             modal_error_m=float(float(y)-exact),
                             correction_error_m=float(float(z)-static_ref),
                             corrected_error_m=float(float(y+z)-value)))
        if not endpoint:
            grid = histories(square, projection, force, times, decay, tau, [count], dt)
            areas = grid[ticks(pairs, dt), 0]
            grid_y = (np.diff(areas)/np.diff(pairs)).ravel()
            for row, y, z, exact, static_ref in zip(
                    rows, grid_y, extra.ravel(), modal, tail, strict=True):
                row["grid_corrected_error_m"] = float(float(y+z)-(exact+static_ref))
        return rows

    result = study(n, count, offsets=offset+np.asarray(shifts), time_check=compare, endpoint=endpoint)
    return dict(n=n, count=count, digits=digits, per_ms=per_ms,
                endpoint_s=endpoint, rows=result["time_check"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=4)
    p.add_argument("--count", type=int, default=128)
    p.add_argument("--digits", type=int, default=40)
    p.add_argument("--endpoint", type=float, default=0.)
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
