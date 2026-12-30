"""Signed P1 omission throughout two drives on the same physical clock."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np

from os_physics.modal_reduction import scan_waveforms, waveform_range
from .base_probe_gap import upward
from .base_probe_panel import problem
from .base_probe_ritz_time import reference
from .base_probe_witness import CASES


def bounds(pair):
    a, b = pair
    return [-upward(-10**12*a), upward(10**12*b)]


def trace(name, subdivisions, local, target_pm=None, tail=False):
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
        local=local, knots_s=knots, interpolation_target_m=target)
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
        lo, hi = waveform_range([wave], [1], (t, t))["range_m"]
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
    return dict(local=local, target_pm=target_pm, tail=tail, subdivisions=subdivisions,
                cases=[first, second], rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--subdivisions", type=int, default=32)
    parser.add_argument("--target-pm", type=int)
    parser.add_argument("--tail", action="store_true", help="omit only modes past the last cut")
    parser.add_argument("--local", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
