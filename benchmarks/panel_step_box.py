"""Test duration and weight ranges against an independent step with one gain and offset."""
import argparse
from fractions import Fraction as F
import json
import math

from mpmath.ctx_iv import MPIntervalContext

from os_physics.panel_partition import _range
from .panel_probe_step import _bounds, synthetic


def response_box(period_s, count, mean_s, spread_s, weight):
    """Outer step shapes at fixed mean, over a rectangle of half spacings and weights."""
    if not (0 < period_s < math.inf and 0 < mean_s < math.inf
            and 0 <= spread_s[0] <= spread_s[1] < math.inf and 0 <= weight[0] <= weight[1] <= 1):
        raise ValueError("check period, mean, half spacings and weights")
    ctx = MPIntervalContext()
    ctx.dps = 45
    w, d = ctx.mpf(list(weight)), ctx.mpf(list(spread_s))
    fast, slow = mean_s-2*(1-w)*d, mean_s+2*w*d
    if fast.a <= 0:
        raise ValueError("need positive fast lag everywhere")
    rows = [(F(0), F(0))]
    for i in range(1, count):
        age = i*ctx.mpf(period_s)
        x, y = 1-ctx.exp(-age/fast), 1-ctx.exp(-age/slow)
        # For fixed lags the step is increasing with the fast weight.
        low = weight[0]*x+(1-ctx.mpf(weight[0]))*y
        high = weight[1]*x+(1-ctx.mpf(weight[1]))*y
        rows.append((max(F(0), F(_bounds(low)[0])), min(F(1), F(_bounds(high)[1]))))
    return rows


def fit(samples_K, error_K, shapes):
    """Outer amplitude interval, then a verified sufficient common witness if possible."""
    if (len(samples_K) != len(shapes) or len(samples_K) < 2 or not 0 <= error_K < math.inf
            or not all(map(math.isfinite, samples_K))):
        raise ValueError("check sample count, readings and error")
    e = F(error_K)
    values = list(map(F, samples_K))
    # Every lower offset bound must be below every upper offset bound.
    def limits(inner):
        lo, hi = F(0), None
        for i, (a, b) in enumerate(shapes):
            for j, (c, d) in enumerate(shapes):
                coefficient = b-c if inner else a-d
                rhs = values[i]-values[j]+2*e
                if coefficient > 0:
                    hi = rhs/coefficient if hi is None else min(hi, rhs/coefficient)
                elif coefficient < 0:
                    lo = max(lo, rhs/coefficient)
                elif rhs < 0:
                    return None
        if hi is not None and (hi <= 0 or lo > hi):
            return None
        return lo, hi

    outer = limits(False)
    if outer is None:
        return dict(excluded=True)
    lo, hi = outer
    result = dict(excluded=False, amplitude_K=[_range([lo])[0],
                                              None if hi is None else _range([hi])[1]])
    inner = limits(True)
    if inner is None:
        return dict(result, unresolved="no uniform witness")
    lo, hi = inner
    amp = (lo+hi)/2 if hi is not None else lo+1
    offset = max(v-e-amp*a for v, (a, _) in zip(values, shapes))
    if not all(v-e <= offset+amp*a <= offset+amp*b <= v+e
               for v, (a, b) in zip(values, shapes)):
        raise ArithmeticError("unverified calibration witness")
    return dict(result, witness=dict(amplitude_K=str(amp), baseline_K=str(offset)))


def study(record, mean_s, spread_s, weight):
    data = record["samples_K"]
    if len(data) < 5:
        raise ValueError("need at least five samples")
    shapes = response_box(record["period_s"], len(data), mean_s, spread_s, weight)
    return dict(mean_s=mean_s, spread_s=spread_s, fast_weight=weight,
                first_five=fit(data[:5], record["error_K"], shapes[:5]),
                full=fit(data, record["error_K"], shapes))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--file", help="panel_probe_step input, default synthetic with 100 µK error")
    parser.add_argument("--mean-s", type=float, nargs="+", default=[.003, .0031])
    parser.add_argument("--spread-s", type=float, nargs=2, default=[0., 9.8e-6])
    parser.add_argument("--fast-weight", type=float, nargs=2, default=[0., 1.])
    args = parser.parse_args()
    if args.file:
        with open(args.file, encoding="utf8") as source:
            record = json.load(source)
    else:
        record = synthetic(error_K=.0001)
    for mean in args.mean_s:
        print(json.dumps(study(record, mean, args.spread_s, args.fast_weight), allow_nan=False))
