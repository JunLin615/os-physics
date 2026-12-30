"""Check two fixed P1 cut witnesses over a shared affine shutter clock."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json

from mpmath import mp
import numpy as np

from os_physics.modal_pencil import _certificate, _cut
from os_physics.modal_reduction import scan_histories
from .base_probe_gap import upward
from .base_probe_panel import problem
from .base_probe_ritz_time import reference


CASES = {
    "A": ("z", (77, 54), (112, 114, 120, 124, 125, 143, 144), (-1, 1), (1, 1)),
    "B": ("", (77, 58), (116, 117, 118, 119, 120, 126, 127, 129, 130), (1, -1), (-1, -1)),
}


def study(name):
    mirror, vertex, cuts, gains, witness = CASES[name]
    (probe, _, _, regions, m, k, square, modes, times,
     loads, read, force, projection, decay) = problem(0, drive=None, mirror=mirror)
    start, vertices, _ = regions[-1]
    row = start+1+vertices.index(vertex)
    window = probe["windows_s"][3]
    tau = probe["readout"]["tau_s"]
    exact = list(map(Q, square))
    bounds, gram, energy = _certificate(m, k, exact, modes, 0)
    edges = []
    for c in cuts:
        box = _cut(bounds, exact, c, gram, energy)
        edges.append(dict(cut=c, gap_lower_s2=-upward(-box["cut_gap_lower_s2"]),
                          projector_error=upward(box["projector_error"])))
    reports = scan_histories(
        m, k, square, modes, [cuts], times, loads, read[row], force, projection[row],
        decay, [window], tau, mass_per_s=20, stiffness_s=Q(1, 10000),
        offset_s=(0, Q(1, 50000)), rate=(Q(9999, 10000), Q(10001, 10000)),
        bits=128, affine=True)

    # Adjacent binary64 labels must remain distinct after clock correction.
    clocks = [*product((-1, 1), repeat=2), (0, 0)]
    samples = [str(Q(t)*(1+Q(v, 10000))+Q(1+u, 100000))
               for u, v in clocks for t in window]
    omitted = np.searchsorted(cuts, np.arange(len(square)), side="right") % 2 == 1
    errors = []
    lines = []
    values = []
    for gain, result, history in zip(gains, reports, force, strict=True):
        out = result[cuts]
        a, b, c, e = out["affine_m"][0][0]
        errors.append(out["readout_error_m"][0])
        lines.append((gain*a, gain*b, gain*c, e))
        ref = reference(square[omitted], projection[row, omitted], history[:, omitted],
                        times, tau, samples, 60, decay=decay[omitted])
        values.append([gain*Q(str(x)) for x in ref])
        for (u, v), x in zip(clocks, ref, strict=True):
            if abs(Q(str(x))-a-b*u-c*v) > e-errors[-1]:
                raise ArithmeticError("residue outside frozen modal enclosure")

    a, b, c, radius = map(sum, zip(*lines, strict=True))
    center = a+b*witness[0]+c*witness[1]
    peak = abs(a)+abs(b)+abs(c)
    scale = 10**12
    return dict(case=name, mirror=mirror, vertex_mm=vertex, gains=gains, edges=edges,
                mechanical_pm=upward(scale*sum(errors)),
                frozen_radius_pm=upward(scale*(radius-sum(errors))),
                witness_pm=[-upward(-scale*(center-radius)), upward(scale*(center+radius))],
                peak_abs_pm=[-upward(-scale*max(Q(), peak-radius)), upward(scale*(peak+radius))],
                residues_pm=[dict(clock=uv, mean_pm=float(scale*(x+y)))
                             for uv, x, y in zip(clocks, *values, strict=True)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=CASES)
    print(json.dumps(study(parser.parse_args().case), allow_nan=False))
