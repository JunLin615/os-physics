"""Subdivide the two synthetic P1 witness clocks without changing gains."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json

import numpy as np

from os_physics.modal_reduction import scan_clock_cells
from .base_probe_gap import upward
from .base_probe_panel import problem
from .base_probe_ritz_time import reference
from .base_probe_witness import CASES


def study(name, divisions):
    mirror, vertex, cuts, gains, _ = CASES[name]
    (probe, _, _, regions, m, k, square, modes, times,
     loads, read, force, projection, decay) = problem(0, drive=None, mirror=mirror)
    start, vertices, _ = regions[-1]
    row = start+1+vertices.index(vertex)
    window = probe["windows_s"][3]
    tau = probe["readout"]["tau_s"]
    cells = scan_clock_cells(
        m, k, square, modes, [cuts], times, loads, read[row], force, projection[row],
        decay, [window], tau, mass_per_s=20, stiffness_s=Q(1, 10000),
        offset_s=(0, Q(1, 50000)), rate=(Q(9999, 10000), Q(10001, 10000)),
        bits=128, divisions=(divisions, divisions))
    omitted = np.searchsorted(cuts, np.arange(len(square)), side="right") % 2 == 1
    clocks = [*product((-1, 1), repeat=2), (0, 0)]
    results = []
    for cell in cells:
        def physical(u, v):
            return tuple((a+b+x*(b-a))/2 for (a, b), x in
                         zip((cell["offset_s"], cell["rate"]), (u, v), strict=True))

        samples = [str(Q(t)*r+s) for s, r in (physical(*uv) for uv in clocks) for t in window]
        lines = []
        for gain, report, history in zip(gains, cell["reports"], force, strict=True):
            out = report[cuts]
            a, b, c, e = out["affine_m"][0][0]
            mechanical = out["readout_error_m"][0]
            lines.append((gain*a, gain*b, gain*c, e, mechanical))
            ref = reference(square[omitted], projection[row, omitted], history[:, omitted],
                            times, tau, samples, 60, decay=decay[omitted])
            for (u, v), x in zip(clocks, ref, strict=True):
                if abs(Q(str(x))-a-b*u-c*v) > e-mechanical:
                    raise ArithmeticError("residue outside frozen modal enclosure")
        a, b, c, radius, mechanical = map(sum, zip(*lines, strict=True))
        peak, witness = max((abs(a+b*u+c*v), physical(u, v)) for u, v in clocks[:-1])
        results.append((max(Q(), peak-radius), peak+radius, witness, radius-mechanical, mechanical))
    lo, _, witness, _, _ = max(results)
    scale = 10**12
    return dict(case=name, divisions=divisions, checks=len(results)*len(gains)*len(clocks),
                peak_abs_pm=[-upward(-scale*lo), upward(scale*max(t[1] for t in results))],
                witness_offset_s=str(witness[0]), witness_rate=str(witness[1]),
                max_frozen_radius_pm=upward(scale*max(t[3] for t in results)),
                mechanical_pm=upward(scale*max(t[4] for t in results)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--divisions", type=int, default=2)
    args = parser.parse_args()
    print(json.dumps(study(args.case, args.divisions), allow_nan=False))
