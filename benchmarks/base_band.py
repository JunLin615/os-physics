"""Separate trigger delay, bandwidth and modal truncation for diagonal gauges."""
import argparse
import json
import math

import numpy as np

from os_physics.solid_gauges import base_gauges
from .base_gauges import request
from .base_gauge_bounds import difference_gain, exact


def experiment(steps, delay_s, tau_s, count):
    case = request(steps)
    if not 0 < tau_s < math.inf or not -.01 <= delay_s <= .05:
        raise ValueError("need positive finite lag and triggers inside the history")
    case.update(count=count, base_m_s2=[[1., 1., 1.]]*(steps+1),
                pairs=dict(diagonal=dict(reference="xz", sensor="yz")))
    a, b = case["gauges"].values()
    a["axis"], b["axis"] = [1,0,1], [0,1,1]
    b["readout"]["tau_s"] = tau_s
    b["sample_times_s"] = [t+delay_s for t in a["sample_times_s"]]
    return case


def audit(steps, delay_s=.001, tau_s=.012):
    rows = []
    for count in (2, 3):
        case = experiment(steps, delay_s, tau_s, count)
        a, b = case["gauges"].values()
        t, u = a["sample_times_s"], b["sample_times_s"]
        lag = a["readout"]["tau_s"]
        frequencies_squared = [4000., 12000.][:count-1]

        def mean(grid, tau):
            return float(sum(exact(grid, tau, w2).mean() for w2 in frequencies_squared)/2)

        baseline = mean(t, lag)
        bandwidth = mean(t, tau_s)-baseline
        timing = mean(u, tau_s)-mean(t, tau_s)
        reference = bandwidth+timing
        estimate = base_gauges(**case)["pairs"]["diagonal"]["sampled"]["indicated_strain"]
        bound = 1.25*(count-1)*max(np.diff(case["times_s"]))**2/8
        rows.append(dict(count=count, bandwidth=bandwidth, timing=timing,
                         interaction=timing-(mean(u, lag)-baseline),
                         reference=reference, estimate=estimate, error=estimate-reference,
                         interpolation_bound=float(bound*difference_gain(t, u, lag, tau_s))))
    reduced, full = rows
    return dict(steps=steps, delay_s=delay_s, sensor_tau_s=tau_s, rows=rows,
                truncation=reduced["reference"]-full["reference"],
                truncation_at_sync=reduced["bandwidth"]-full["bandwidth"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=128)
    parser.add_argument("--delay-s", type=float, default=.001)
    parser.add_argument("--tau-s", type=float, default=.012)
    parser.add_argument("--emit", type=int, choices=[2,3])
    parser.add_argument("--offset-s", type=float, help="independent symmetric trigger tolerances for --emit")
    args = parser.parse_args()
    inputs = args.steps, args.delay_s, args.tau_s
    result = experiment(*inputs, args.emit) if args.emit else audit(*inputs)
    if args.offset_s is not None:
        if not args.emit or not 0 <= args.offset_s <= min(.01, .01+args.delay_s, .05-args.delay_s):
            parser.error("use --emit with a nonnegative tolerance inside both shutters")
        result["pairs"]["diagonal"]["shared_offset_s"] = [-args.offset_s, args.offset_s]
        for gauge in result["gauges"].values():
            gauge["sample_offset_s"] = [-args.offset_s, args.offset_s]
    print(json.dumps(result, allow_nan=False))
