"""Test a two-path step against independently timed rectangular windows."""
import argparse
from fractions import Fraction as F
import json
import math

from mpmath.ctx_iv import MPIntervalContext

from .panel_probe_step import _bounds
from .panel_step_box import fit


def rise(ctx, tau, start, width):
    """Mean normalized step, zero before trigger. Integrate only positive ages."""
    s, h = ctx.mpf(start), ctx.mpf(width)
    if not width:
        return 1-ctx.exp(-s/tau) if start > 0 else ctx.mpf(0)
    if start <= -width:
        return ctx.mpf(0)
    if start < 0:
        return (s+h+tau*ctx.expm1(-(s+h)/tau))/h
    return 1+ctx.exp(-s/tau)*ctx.expm1(-h/tau)*tau/h


def adjustable(data, error, inside, outer):
    """Verify attainable responses within independently variable windows."""
    if "witness" in outer or outer["excluded"] or any(a > b for a, b in inside):
        return outer
    lo, hi = outer["amplitude_K"]
    amplitude = (F(lo)+F(hi))/2 if hi is not None else F(lo)+1
    baseline = max(F(v)-F(error)-amplitude*b for v, (_, b) in zip(data, inside))
    targets = []
    for y, (a, b) in zip(data, inside):
        target = max(a, (F(y)-F(error)-baseline)/amplitude)
        if target > b or abs(baseline+amplitude*target-F(y)) > F(error):
            return outer
        targets.append(str(target))
    outer["uniform_unresolved"] = outer.pop("unresolved")
    return dict(outer, adjustable_witness=dict(amplitude_K=str(amplitude),
                                              baseline_K=str(baseline), targets=targets))


def study(record, mean_s, spread_s, weight):
    if not (0 < mean_s < math.inf and 0 <= spread_s < math.inf and 0 <= weight <= 1):
        raise ValueError("check mean, half spacing and fast fraction")
    ctx = MPIntervalContext()
    ctx.dps = 45
    w, d = ctx.mpf(weight), ctx.mpf(spread_s)
    fast, slow = mean_s-2*(1-w)*d, mean_s+2*w*d
    if fast.a <= 0:
        raise ValueError("need positive path lags")
    windows = record["windows_s"]
    if len(windows) < 5 or len(windows) != len(record["samples_K"]):
        raise ValueError("match at least five windows and readings")
    shapes, inside = [], []
    for (a, b), (u, v) in windows:
        if not -math.inf < a <= b < math.inf or not 0 <= u <= v < math.inf:
            raise ValueError("check window start and duration limits")

        def read(t, h):
            return w*rise(ctx, fast, t, h)+(1-w)*rise(ctx, slow, t, h)

        # Uniform exposure is an average of the monotone step at t+h*U.
        low = _bounds(read(a, u))
        high = _bounds(read(b, v))
        shapes.append((max(0., low[0]), min(1., high[1])))
        inside.append((F(low[1]), F(high[0])) if b > -v else (F(0), F(0)))

    exact = [(F(a), F(b)) for a, b in shapes]
    data = record["samples_K"]

    def compare(n):
        result = fit(data[:n], record["error_K"], exact[:n])
        return adjustable(data[:n], record["error_K"], inside[:n], result)

    return dict(mean_s=mean_s, spread_s=spread_s, fast_weight=weight, responses=shapes,
                first_five=compare(5), full=compare(len(data)))


def synthetic():
    """1 K step from 300 K. First exposure crosses t=0."""
    windows = [(-.0005, .001), (.002, .002), (.005, .00025), (.008, 0.),
               (.011, .003), (.015, .001), (.019, .002)]
    def average(tau, t, h):
        if not h:
            return 1-math.exp(-t/tau)
        lo, hi = max(t, 0.), max(t+h, 0.)
        return ((hi-lo)+tau*(math.exp(-hi/tau)-math.exp(-lo/tau)))/h
    return dict(samples_K=[300+.75*average(.0025, t, h)+.25*average(.0045, t, h)
                           for t, h in windows], error_K=.0001,
                windows_s=[[[t, t], [h, h]] for t, h in windows])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--file", help="JSON with windows_s, samples_K and error_K")
    p.add_argument("--mean-s", type=float, nargs="+", default=[.003, .0031])
    p.add_argument("--spread-s", type=float, default=.001)
    p.add_argument("--fast-weight", type=float, default=.75)
    p.add_argument("--start-radius-s", type=float, default=0., help="expand each start independently")
    args = p.parse_args()
    if args.file:
        with open(args.file, encoding="utf8") as source:
            data = json.load(source)
    else:
        data = synthetic()
    if not 0 <= args.start_radius_s < math.inf:
        p.error("start radius must be finite and nonnegative")
    for start, _ in data["windows_s"]:
        start[0] -= args.start_radius_s
        start[1] += args.start_radius_s
    for mean in args.mean_s:
        result = study(data, mean, args.spread_s, args.fast_weight)
        print(json.dumps(dict(input=data, result=result), allow_nan=False))
