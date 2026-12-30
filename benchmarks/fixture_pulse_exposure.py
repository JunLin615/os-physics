"""Extrema and gated means of the space-time interaction on common pulse clocks."""
import argparse
from bisect import bisect_right
import json
from math import fsum

from .fixture_dynamic import exposure
from .fixture_patch_pulse import AXES, cross


def window(traces, start_s, end_s):
    """Integrate the signed interaction before taking extrema."""
    signs = dict(both=1, space=-1, time=-1, base=1)
    components = {k: exposure(traces[k], start_s, end_s) for k in signs}
    clocks = {k: [r["time_s"] for r in traces[k]] for k in signs}
    knots = sorted({start_s, end_s} | {t for times in clocks.values()
                                       for t in times if start_s < t < end_s})
    areas, bounds = [], []
    for lo, hi in zip(knots, knots[1:]):
        # Start afresh on each common segment to preserve small jumps
        # between a predicted right endpoint and the next stored anchor.
        values, rates, accelerations = [], [], []
        for key, sign in signs.items():
            i = bisect_right(clocks[key], lo)-1
            a, b = traces[key][i:i+2]
            dt = lo-a["time_s"]
            rate = a["tilt_rate_nrad_s"]
            accel = (b["tilt_rate_nrad_s"]-rate)/(b["time_s"]-a["time_s"])
            values.append(sign*(a["tilt_nrad"]+dt*(rate+dt*accel/2)))
            rates.append(sign*(rate+dt*accel))
            accelerations.append(sign*accel)
        u, v, g = map(fsum, (values, rates, accelerations))
        h = hi-lo
        areas.append(h*(u+h*(v/2+h*g/6)))
        bounds.extend([u, u+h*(v+h*g/2)])
        if g and 0 < -v/g < h:
            bounds.append(u-v*v/(2*g))
    mean = fsum(areas)/(end_s-start_s)
    check = fsum(s*components[k]["mean_nrad"] for k, s in signs.items())
    return dict(start_s=start_s, end_s=end_s, components=components,
                mean_nrad=mean, min_nrad=min(bounds), max_nrad=max(bounds),
                mean_closure_nrad=mean-check)


def study(axis, windows, **settings):
    traces = {}
    run = cross(axis, angle_traces=traces, **settings)
    if "unresolved" in run:
        return run
    return dict(run, angle_traces=traces, exposures=[window(traces, *gate) for gate in windows])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("axis", choices=AXES)
    parser.add_argument("--substeps", type=int, default=1)
    parser.add_argument("--alpha-per-s", type=float, default=0.)
    parser.add_argument("--beta-s", type=float, default=0.)
    parser.add_argument("--depth", type=int, default=2)
    parser.add_argument("--counts", type=int, nargs=4, default=(1, 1, 1, 1))
    parser.add_argument("--window", action="append", type=float, nargs=2)
    args = parser.parse_args()
    gates = args.window or [(0., 3.e-6), (3.e-6, 6.e-6), (2.e-6, 4.e-6)]
    print(json.dumps(study(args.axis, gates, substeps=args.substeps,
                           depth=args.depth, counts=args.counts,
                           alpha_per_s=args.alpha_per_s, beta_s=args.beta_s), allow_nan=False))
