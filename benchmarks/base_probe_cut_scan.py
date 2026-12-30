"""Compare discrete P1 truncation errors without assuming nested readout accuracy."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np

from os_physics.modal_reduction import scan
from .base_probe_gap import upward
from .base_probe_panel import problem


def study(counts, bits=128):
    (probe, sizes, _, regions, m, k, square, modes, times,
     loads, read, force, projection, decay) = problem(0)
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
    for row in study(parser.parse_args().counts):
        print(json.dumps(row, allow_nan=False))
