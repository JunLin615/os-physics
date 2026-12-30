"""Mean signed omission for all five original gates of two synthetic drives."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
import math

import numpy as np

from os_physics.modal_wave_gates import waveform_gates
from .base_probe_panel import problem
from .base_probe_ritz_time import reference
from .base_probe_signed_wave import bounds, trace
from .base_probe_witness import CASES


CLOCKS = [*product((-100, 100), (0, 20)), (0, 10)]


def checks(name):
    mirror, vertex, cuts, gains, _ = CASES[name]
    (probe, _, _, regions, _, _, square, _, times,
     _, _, force, projection, decay) = problem(0, drive=None, mirror=mirror)
    start, vertices, _ = regions[-1]
    row = start+1+vertices.index(vertex)
    windows = probe["windows_s"]
    omitted = np.searchsorted(cuts, np.arange(len(square)), side="right") % 2 == 1
    samples = [str(Q(t)*(1+Q(rate, 10**6))+Q(offset, 10**6))
               for rate, offset in CLOCKS for pair in windows for t in pair]
    means = []
    for gain, drive in zip(gains, force, strict=True):
        values = reference(square[omitted], projection[row, omitted], drive[:, omitted],
                           times, probe["readout"]["tau_s"], samples, 60, decay=decay[omitted])
        means.append([gain*Q(str(v)) for v in values])
    return windows, np.array(means, object).sum(axis=0).reshape(len(CLOCKS), -1)


def study(target_pm=Q(1), max_split=64, restart=False):
    waves, reports, refs = [], [], []
    for name in "AB":
        wave, _, report = trace(name, 8, True, target_pm, max_split=max_split, restart=restart)
        windows, reference_means = checks(name)
        if refs and windows != labels:
            raise ValueError("require common gate labels")
        labels = windows
        waves.append(wave)
        reports.append(report)
        refs.append(reference_means)

    rows = np.eye(5, dtype=int).tolist()+[[0, -1, 1, 0, 0], [0, 0, 0, -1, 1]]

    frozen = []
    for wave, report in zip(waves, reports, strict=True):
        # Remove the mechanical allowance to within one reported ulp.
        allowance = Q(math.nextafter(report["mechanical_pm"], 0))/10**12
        frozen.append(dict(wave, samples_m=[(a+allowance, b-allowance)
                                           for a, b in wave["samples_m"]]))

    def evaluate(r, s, d, e, traces=waves):
        return waveform_gates(traces, [1, -1], labels, rows,
                              rate=(1+r/10**6, 1+s/10**6), offset_s=(d/10**6, e/10**6))

    samples = []
    for (ppm, us), values in zip(CLOCKS, refs[0]-refs[1], strict=True):
        true = rows @ values
        intervals = evaluate(Q(ppm), Q(ppm), Q(us), Q(us), frozen)
        missed = [i for i, ((a, b), v) in enumerate(zip(intervals, true, strict=True))
                  if not a <= v <= b]
        samples.append(dict(rate_ppm=ppm, offset_us=us, reference_pm=list(map(float, true*10**12)),
                            frozen_pm=list(map(bounds, intervals)), missed_indices=missed))

    def cover(n):
        cells = waveform_gates(waves, [1, -1], labels, rows, divisions=n,
                               rate=(Q(9999, 10000), Q(10001, 10000)), offset_s=(0, Q(1, 50000)))
        return list(map(bounds, cells))

    return dict(target_pm=str(target_pm), max_split=max_split, restart=restart,
                cases=reports, windows_s=labels, contrasts=rows, samples=samples,
                single_pm=cover(1), split_pm=cover(8))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target-pm", type=Q, default=Q(1))
    parser.add_argument("--max-split", type=int, default=64)
    parser.add_argument("--restart", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
