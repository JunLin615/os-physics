"""Compare discrete P1 truncation errors without assuming nested readout accuracy."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np

from os_physics.modal_reduction import rank_bands, scan, signed_bands
from os_physics.modal_gate_box import averages
from .base_probe_gap import upward
from .base_probe_panel import problem


def study(counts, bits=128, signed=False, exchange=False):
    (probe, sizes, _, regions, m, k, square, modes, times,
     loads, read, force, projection, decay) = problem(0)
    if signed or exchange:
        terms = np.zeros((len(projection), 6, len(square)), object)
        propagation = Q()
        for j in range(80, len(square)):
            box = averages([square[j]], [decay[j]], [1], times, force[:, j:j+1],
                           probe["windows_s"], probe["readout"]["tau_s"], bits=bits)
            means = [(a+b)/2 for a, b in box]
            propagation += max(map(Q, abs(projection[:, j])))*max(b-a for a, b in box)
            terms[:, :, j] = np.outer(list(map(Q, projection[:, j])), means+[means[2]-means[1]])
        from os_physics.modal_pencil import _certificate, _cut, _estimate, _prepare
        exact = list(map(Q, square))
        bounds, gram, energy = _certificate(m, k, exact, modes, 0)
        t, load, reads, f, p, d, alpha, beta, _ = _prepare(
            modes, times, loads, read, force, projection, decay, len(square), len(square),
            20, Q(1, 10000))
        width = 1 if exchange else 5
        allowances = []
        for c in range(80, len(square), width):
            cut = _cut(bounds, exact, c, gram, energy)
            estimates = _estimate(cut, exact, c, t, load, reads, f[:, c:],
                                  p[:, c:], d[c:], alpha, beta)
            allowances.append(2*max(x["readout_error_m"] for x in estimates))
        counts = [120]
        for swaps in ((1, 2) if exchange else (None,)):
            trial = signed_bands(terms.reshape(-1, len(square)), keep=120, prefix=80,
                                 width=width, quantum=Q(1, 10**18), exchanges=swaps)
            # Each swap changes up to four boundaries plus the initial cut.
            limit = len(allowances) if swaps is None else 1+4*swaps
            physical = sum(sorted(allowances, reverse=True)[:limit])
            lower = trial["second_peak"]-trial["allowance"]-physical-propagation
            trial.update(physical_m=upward(physical), integration_m=upward(propagation),
                         alternative_floor_m=-upward(-lower), swaps=swaps)
            print(json.dumps(trial, default=str), flush=True)
            counts.append(trial["boundaries"])
    elif counts is None:
        choices = {w: rank_bands(square, force, projection, keep=120, prefix=80, width=w)
                   for w in (1, 5, 10, 20)}
        print(json.dumps(dict(width_to_boundaries=choices)), flush=True)
        counts = [120, *dict.fromkeys(choices.values())]
    boxes = scan(m, k, square, modes, counts, times, loads, read, force, projection,
                 decay, probe["windows_s"], probe["readout"]["tau_s"], mass_per_s=20,
                 stiffness_s=Q(1, 10000), offset_s=(0, Q(1, 50000)),
                 rate=(Q(9999, 10000), Q(10001, 10000)),
                 contrasts=np.vstack((np.eye(5), [0, -1, 1, 0, 0])), bits=bits)

    def peak(rows):
        pairs = [pair for row in rows for pair in row]
        return [-upward(-max(max(lo, -hi, Q()) for lo, hi in pairs)),
                upward(max(max(-lo, hi) for lo, hi in pairs))]

    for c, box in boxes.items():
        if "unresolved" in box:
            yield dict(count=c, **box)
            continue
        results = box["intervals_m"]
        panels = []
        for (dy, dz), (i, vertices, _) in zip(sizes, regions, strict=True):
            panels.append(dict(half_width_mm=[float(dy), float(dz)],
                               uniform_peak_m=peak(results[i:i+1]),
                               unrestricted_peak_m=peak(results[i+1:i+1+len(vertices)])))
        yield dict(count=c, panels=panels, bits=bits,
                   cut_gap_lower_s2=-upward(-box["cut_gap_lower_s2"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", nargs="+", type=int, default=[90, 120, 140, 150, 160, 170])
    parser.add_argument("--rank", action="store_true")
    parser.add_argument("--signed", action="store_true")
    parser.add_argument("--exchange", action="store_true")
    args = parser.parse_args()
    for row in study(None if args.rank else args.counts, signed=args.signed, exchange=args.exchange):
        print(json.dumps(row, allow_nan=False))
