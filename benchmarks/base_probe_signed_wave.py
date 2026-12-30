"""Signed P1 omission throughout two drives on the same physical clock."""
import argparse
from bisect import bisect_left, bisect_right
from fractions import Fraction as Q
from itertools import product
import json

import numpy as np

from os_physics.modal_reduction import scan_waveforms, waveform_range
from .base_probe_clock_polygon import clock_polygon
from .base_probe_gap import upward
from .base_probe_panel import problem
from .base_probe_ritz_time import reference
from .base_probe_witness import CASES


def bounds(pair):
    a, b = pair
    return [-upward(-10**12*a), upward(10**12*b)]


def section(wave, start, end):
    """Bracket the query on a calculated trace, preserving its original pieces."""
    nodes = wave["times_s"]
    j = min(len(nodes)-2, bisect_right(nodes, start)-1)
    k = max(j+1, bisect_left(nodes, end))
    return dict(times_s=nodes[j:k+1], samples_m=wave["samples_m"][j:k+1],
                interpolation_m=wave["interpolation_m"][j:k])


def sample_range(wave, t):
    return waveform_range([section(wave, t, t)], [1], (t, t))["range_m"]


def common_clock(a, b, labels, divisions=8):
    """Cover both positive labels with the same offset and rate."""
    if type(divisions) is not int or divisions < 1 or len(labels) != 2 or min(labels) < 0:
        raise ValueError("require positive divisions and two nonnegative labels")
    scale = Q(1, 10000)
    shift = Q(1, 100000)

    def evaluate(u, v, width):
        readings = []
        for t in labels:
            lo = Q(t)*(1+scale*u)+shift*(1+v)
            hi = lo+width*(Q(t)*scale+shift)
            pair = [section(wave, lo, hi) for wave in (a, b)]
            readings.append(waveform_range(pair, [1, -1], (lo, hi))["range_m"])
        (x, y), (p, q) = readings
        return readings, (p-y, q-x)

    samples = []
    for u, v in [*product((-1, 1), repeat=2), (0, 0)]:
        readings, change = evaluate(u, v, 0)
        samples.append(dict(rate_ppm=100*u, offset_us=10*(1+v),
                            starts_pm=list(map(bounds, readings)), change_pm=bounds(change)))
    step = Q(2, divisions)
    cells = [evaluate(i*step-1, j*step-1, step)[1]
             for i, j in product(range(divisions), repeat=2)]
    return dict(divisions=divisions, samples=samples,
                change_pm=bounds((min(x for x, _ in cells), max(y for _, y in cells))),
                independent_pm=bounds(evaluate(-1, -1, 2)[1]))


def trace(name, subdivisions, local, target_pm=None, tail=False, *, max_split=64, restart=False):
    mirror, vertex, cuts, gains, _ = CASES[name]
    if tail:
        cuts = cuts[-1:]
    (probe, _, _, regions, m, k, square, modes, times,
     loads, read, force, projection, decay) = problem(0, drive=None, mirror=mirror)
    start, vertices, _ = regions[-1]
    row = start+1+vertices.index(vertex)
    tau = probe["readout"]["tau_s"]
    # Keep the signed sum exact for both the ideal and the frozen loads.
    load = sum(g*x for g, x in zip(gains, loads, strict=True))
    frozen = sum(g*np.vectorize(Q, otypes=[object])(x) for g, x in zip(gains, force, strict=True))
    windows = [(Q(t)*Q(9999, 10000), Q(t)*Q(10001, 10000)+Q(1, 50000))
               for t, _ in probe["windows_s"][3:]]
    target = None if target_pm is None else Q(target_pm)/10**12
    knots = [] if target is None else [t for interval in windows for t in interval]
    out, = scan_waveforms(
        m, k, square, modes, [cuts], times, [load], read[row], [frozen], projection[row],
        decay, tau, mass_per_s=20, stiffness_s=Q(1, 10000), bits=128, subdivisions=subdivisions,
        local=local, knots_s=knots, interpolation_target_m=target,
        max_split=max_split, restart=restart)
    wave, = out[cuts]["waveforms"]
    mechanical, = out[cuts]["readout_error_m"]
    nodes = wave["times_s"]
    samples = nodes+[(a+b)/2 for a, b in zip(nodes, nodes[1:])]+[v for w in windows for v in w]
    omitted = np.searchsorted(cuts, np.arange(len(square)), side="right") % 2 == 1
    # Sum separate high precision histories for comparison.
    values = sum(g*np.array(reference(
        square[omitted], projection[row, omitted], f[:, omitted], times, tau,
        list(map(str, samples)), 60, decay=decay[omitted], instantaneous=True), object)
        for g, f in zip(gains, force, strict=True))
    missed = []
    for t, value in zip(samples, values, strict=True):
        lo, hi = sample_range(wave, t)
        if not lo+mechanical <= Q(str(value)) <= hi-mechanical:
            missed.append(str(t))
    return wave, windows, dict(case=name, gains=gains, vertex_mm=vertex, cuts=cuts,
                               pieces=len(nodes)-1,
                               over_target=None if target is None else sum(
                                   e > target for e in wave["interpolation_m"]),
                               mechanical_pm=upward(10**12*mechanical),
                               max_interpolation_pm=upward(10**12*max(wave["interpolation_m"])),
                               max_frozen_pm=upward(10**12*max((b-a)/2-mechanical
                                                            for a, b in wave["samples_m"])),
                               checks=len(samples), missed_s=missed)


def study(subdivisions, local=False, target_pm=None, tail=False):
    a, windows, first = trace("A", subdivisions, local, target_pm, tail)
    b, other, second = trace("B", subdivisions, local, target_pm, tail)
    if windows != other:
        raise ValueError("expected common label times")
    rows = []
    for interval in [(a["times_s"][0], a["times_s"][-1]), *windows]:
        one = waveform_range([a], [1], interval)
        two = waveform_range([b], [1], interval)
        shared = waveform_range([a, b], [1, -1], interval)
        lo, hi = one["range_m"]
        low, high = two["range_m"]

        def report(out):
            return dict(range_pm=bounds(out["range_m"]), peak_abs_pm=bounds(out["peak_abs_m"]),
                        witness_s=str(out["witness_s"]))

        rows.append(dict(interval_s=list(map(str, interval)), A=report(one), B=report(two),
                         shared_A_minus_B=report(shared), independent_pm=bounds((lo-high, hi-low))))
    labels = [lo*Q(10000, 9999) for lo, _ in windows]
    clock = common_clock(a, b, labels)
    clock["polygon"] = clock_polygon(a, b, labels)
    return dict(clock=clock, local=local, target_pm=target_pm, tail=tail, subdivisions=subdivisions,
                cases=[first, second], rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--subdivisions", type=int, default=32)
    parser.add_argument("--target-pm", type=int)
    parser.add_argument("--tail", action="store_true", help="omit only modes past the last cut")
    parser.add_argument("--local", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
