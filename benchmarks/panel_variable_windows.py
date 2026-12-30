"""Test a two-path step against independently timed rectangular windows."""
import argparse
import json
import math

from os_physics.probe_step import adjustable, rise, fit_windows as study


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
