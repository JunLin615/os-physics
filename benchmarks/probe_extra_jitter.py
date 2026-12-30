"""Bracket separation or demonstrate ambiguity with unknown extra trigger jitter."""
import argparse
from fractions import Fraction as F
from itertools import product
import json
import math

from os_physics.panel_partition import _range
from os_physics.probe_step import _window_shapes
from .probe_lag_box import request
from .probe_supplement import vertices


def polygon(scale, start, width, jitter, error):
    run, = request()["options"]["companions"]
    record = run["record"]

    def response(windows):
        return _window_shapes(windows, .003, .001, .75, run["rise_s"], run["initial_fractions"],
                              run["pulse_s"], [[1., 1.], [scale, scale]])[0]

    old = response(record["windows_s"])
    outer = vertices(record["samples_K"], old, record["error_K"])
    # Reverse endpoint roles to require every enclosed old response to fit.
    inner = vertices(record["samples_K"], [(b, a) for a, b in old], record["error_K"])
    e = F(error)
    bounds = _range([F(start)-F(jitter), F(start)+F(jitter)])
    (low, high), = response([[bounds, [width]*2]])
    predicted = (min(x*F(low)+y-e for x, y in outer), max(x*F(high)+y+e for x, y in outer))
    points = []
    for t in sorted({math.nextafter(bounds[0], math.inf), start, math.nextafter(bounds[1], -math.inf)}):
        if abs(F(t)-F(start)) > F(jitter):
            continue
        (a, b), = response([[[t]*2, [width]*2]])
        # Each reported value is feasible for every response within [a,b].
        ranges = [(x*F(b)+y-e, x*F(a)+y+e, x, y) for x, y in inner if x > 0]
        ranges = [r for r in ranges if r[0] <= r[1]]
        if ranges:
            points.append((t, min(ranges), max(ranges, key=lambda r: r[1])))
    return predicted, points


def witness(target, row):
    t, (a, _, x, y), (_, b, u, v) = row
    weight = (target-a)/(b-a) if a != b else F(0)
    return dict(start_s=t, amplitude_K=str(x+weight*(u-x)), baseline_K=str(y+weight*(v-y)))


def study(jitter=1e-8, error=.00008, start=.018, width=.00025):
    if not all(0 <= v < math.inf for v in (jitter, error, width)) or not math.isfinite(start):
        raise ValueError("check exposure, timing and allowance")
    scales = [.9990625, 1.0009375]
    ((a, b), left), ((c, d), right) = [polygon(s, start, width, jitter, error) for s in scales]
    gap = max(c-b, a-d)
    result = dict(jitter_s=jitter, error_K=error, start_s=start, width_s=width,
                  slow_scales=scales, gap_K=_range([gap]), separated=gap > 0)
    if gap > 0:
        return result
    for p, q in product(left, right):
        lo, hi = max(p[1][0], q[1][0]), min(p[2][1], q[2][1])
        if lo <= hi:
            target = (lo+hi)/2
            return dict(result, reading_K=str(target), witnesses=[witness(target, r) for r in (p, q)])
    return dict(result, unresolved=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jitter", nargs="+", type=float, default=[0., 5e-9, 1e-8, 2e-8])
    parser.add_argument("--error", type=float, default=.00008)
    args = parser.parse_args()
    for jitter in args.jitter:
        print(json.dumps(study(jitter, args.error), allow_nan=False))
