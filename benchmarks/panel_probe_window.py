"""Correct two-path step weights for delayed, equally spaced rectangular exposures."""
import argparse
import json
import math

from mpmath.ctx_iv import MPIntervalContext

from .panel_probe_step import _bounds, infer, synthetic


def attenuation(iv, tau, start, duration):
    """Average exp(-age/tau) over the first rectangular exposure."""
    value = iv.exp(-start/tau)
    if duration == 0:
        return value
    u = duration/tau
    return value*(-iv.expm1(-u))/u


def study(record, delay_s=(0., 0.), width_s=(0., 0.)):
    """Interpret the same apparent amplitudes under another acquisition schedule."""
    for a, b in (delay_s, width_s):
        if not 0 <= a <= b < math.inf:
            raise ValueError("ordered nonnegative delay and width limits required")
    apparent = infer(**record)
    result = dict(apparent=apparent, delay_s=delay_s, width_s=width_s)
    if "incompatible" in apparent or "unresolved" in apparent:
        return dict(result, **{k: apparent[k] for k in ("incompatible", "unresolved")
                               if k in apparent})
    q = apparent["fast_weight"]
    if not 0 < q[0] <= q[1] < 1 or min(apparent[k][0] for k in ("fast_s", "slow_s")) <= 0:
        return dict(result, unresolved="floating presentation reached a path boundary")
    iv = MPIntervalContext()
    iv.dps = 45
    a, b = apparent["fast_s"], apparent["slow_s"]
    # The ratio is a slow-tail-weighted mean of a decreasing
    # exponential. It decreases with both common delay and duration.
    def attenuation_ratio(i):
        def factor(t):
            return attenuation(iv, iv.mpf(t), delay_s[i], width_s[i])
        return factor(a[1-i])/factor(b[i])

    lower = attenuation_ratio(1)
    upper = attenuation_ratio(0)
    ratio = 1/iv.mpf(q)-1
    w = 1/(1+ratio*iv.mpf([lower.a, upper.b]))
    # The true fast fraction is at least the apparent one. Delay and
    # averaging suppress the faster tail more than the slower tail.
    lo, hi = max(q[0], _bounds(w)[0]), min(1., _bounds(w)[1])
    mean_low = iv.mpf(hi)*a[0]+(1-iv.mpf(hi))*b[0]
    mean_high = iv.mpf(lo)*a[1]+(1-iv.mpf(lo))*b[1]
    return dict(result, fast_weight=[lo, hi],
                mean_s=[_bounds(mean_low)[0], _bounds(mean_high)[1]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--file", help="panel_probe_step input, default synthetic at 10 nK")
    parser.add_argument("--delay-s", nargs=2, type=float, default=[0., 0.])
    parser.add_argument("--width-s", nargs=2, type=float, default=[0., 0.])
    args = parser.parse_args()
    if args.file:
        with open(args.file, encoding="utf8") as source:
            record = json.load(source)
    else:
        record = synthetic()
    print(json.dumps(study(record, args.delay_s, args.width_s), allow_nan=False))
