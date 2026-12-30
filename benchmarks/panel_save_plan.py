"""Plan strip saves over continuous sensitivity and lag ranges for multiple windows."""
import argparse
from heapq import heappop, heappush
import json
from math import exp, expm1, log1p

import numpy as np

from benchmarks.panel_layer_null import spectrum
from benchmarks.panel_layer_pulse import pulse
from os_physics._grid_probes import _chord_peak


def weight(left, right, window, lag):
    """Bound the integral of the filter kernel over one save interval."""
    start, end = window
    if left >= end:
        return 0.
    # At every lag, the window kernel is maximized at opening or
    # at the closer endpoint. Maximize that value over lag.
    t = min(max(start, left), right)
    p = max(start-t, 0.)
    span = end-max(start, t)
    best = span/log1p(span/p) if p else lag[0]
    tau = min(lag[1], max(lag[0], best))
    peak = exp(-p/tau)*(-expm1(-span/tau))/(end-start)
    return min(1., peak*(right-left))


def plan(nx=128, ny=20, denominator=64, windows=((.09, .11), (.115, .15)),
         lag=(.008, .012), outer=(.5, .75), intervals=64):
    if (not windows or any(not 0 <= a < b <= .2 for a, b in windows)
            or not 0 < lag[0] <= lag[1] < np.inf or not 0 <= outer[0] <= outer[1] <= 1
            or type(intervals) is not int or intervals < 2):
        raise ValueError("require ordered lag and weight ranges, valid windows and at least two intervals")
    rate, zones = spectrum(nx, ny, denominator)
    hot = -np.expm1(-.1*rate)
    modes = np.stack([(1-w)*zones[0]+w*zones[1] for w in outer])

    def local(a, b):
        # Each mode has a constant offset plus amplitude exp(-rate*t).
        factor = -np.exp(-rate*a) if a < .1 else hot*np.exp(-rate*(a-.1))
        signed = modes*(factor*_chord_peak((b-a)*rate))
        plus = signed.clip(min=0).sum(axis=(1, 2))
        minus = -signed.clip(max=0).sum(axis=(1, 2))
        return np.outer([weight(a, b, w, lag) for w in windows], np.maximum(plus, minus))

    queue = []
    def push(a, b):
        values = local(a, b)
        heappush(queue, (-float(values.max()), a, b, values))

    push(0., .1)
    push(.1, .2)
    for _ in range(intervals-2):
        worst, a, b, _ = heappop(queue)
        mid = (a+b)/2
        if not a < mid < b or worst == 0:
            raise ValueError("no further resolvable split")
        push(a, mid)
        push(mid, b)
    times = sorted([row[1] for row in queue]+[.2])
    uniform = np.r_[np.linspace(0., .1, intervals//2+1), np.linspace(.1, .2, intervals-intervals//2+1)[1:]]
    evenly = sum(local(a, b) for a, b in zip(uniform, uniform[1:]))
    adaptive = sum(row[3] for row in queue)
    return dict(nx=nx, ny=ny, denominator=denominator, windows_s=windows, lag_s=lag, outer=outer,
                times_s=times, uniform_upper_uK=(1e6*evenly.max(axis=1)).tolist(),
                planned_upper_uK=(1e6*adaptive.max(axis=1)).tolist())


def emit(report, lag):
    if not report["lag_s"][0] <= lag <= report["lag_s"][1]:
        raise ValueError("lag must lie within the planned range")
    data = pulse(report["nx"], report["ny"], report["denominator"], 1)
    times = report["times_s"]
    source = data["extra_power_W"]
    data.update(times_s=times, extra_power_W=[source[int(t >= .1)] for t in times[:-1]])
    for box in data["grid_probes"].values():
        box.update(lag_s=lag, windows_s=[list(w) for w in report["windows_s"]], sampling_audit=True)
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nx", type=int, default=128)
    p.add_argument("--ny", type=int, default=20)
    p.add_argument("--denominator", type=int, default=64)
    p.add_argument("--lag", type=float, nargs=2, default=[.008, .012])
    p.add_argument("--outer", type=float, nargs=2, default=[.5, .75])
    p.add_argument("--window", type=float, nargs=2, action="append", dest="windows",
                   default=argparse.SUPPRESS)
    p.add_argument("--intervals", type=int, default=64)
    p.add_argument("--emit-lag", type=float)
    args = vars(p.parse_args())
    tau = args.pop("emit_lag")
    result = plan(**args)
    print(json.dumps(result if tau is None else emit(result, tau), allow_nan=False))
