"""Compare truncations under a common physical loading and exposure model."""
from fractions import Fraction as Q

import numpy as np

from .modal_gate_box import _exact, clock_averages
from .modal_pencil import _certificate, _cut, _estimate, _prepare


def scan(mass, stiffness, square, modes, counts, times, loads, readout,
         force, projection, decay, windows, tau=None, *, mass_per_s, stiffness_s,
         offset_s=(0, 0), rate=(1, 1), contrasts=None, bits=160):
    """Enclose full minus retained gate means for each specified count.

    Use full modal arrays and reference data as in modal_pencil.tail_error
    with count=0. Use the same windows, affine clock, lag and optional
    signed contrasts as modal_gate_box.clock_averages. Shared initial
    sensor indications cancel. Each resolved cut reports a list of rows
    even for a single readout. No monotonicity in count is assumed.
    """
    square = list(map(_exact, square))
    n = len(square)
    counts = list(counts)
    if (not counts or any(type(c) is not int or not 0 < c < n for c in counts)
            or len(set(counts)) != len(counts)):
        raise ValueError("supply distinct positive counts below the spectrum size")
    bounds, _, _ = _certificate(mass, stiffness, square, modes, 0)
    inputs = _prepare(modes, times, loads, readout, force, projection, decay,
                      n, n, mass_per_s, stiffness_s)
    times, load, reads, f, projections, d, alpha, beta, _ = inputs
    reports, rows, cuts = {}, [], {}
    for c in counts:
        try:
            cut = _cut(bounds, square, c)
        except ArithmeticError as exc:
            reports[c] = dict(unresolved=str(exc))
            continue
        cuts[c] = _estimate(cut, square, c, times, load, reads, f[:, c:],
                            projections[:, c:], d[c:], alpha, beta)
        # Share transitions across all cuts. Zero weights exclude retained
        # modes only in this additional error calculation.
        weights = projections.copy()
        weights[:, :c] = Q()
        rows.extend(weights)
    if not rows:
        return reports
    boxes = iter(clock_averages(square, d, rows, times, f, windows, tau,
                                offset_s=offset_s, rate=rate, contrasts=contrasts, bits=bits))
    for c, estimates in cuts.items():
        intervals = []
        for estimate in estimates:
            error = estimate["readout_error_m"]
            box = next(boxes)
            if contrasts is None:
                radii = [error]*len(box)
            else:
                radii = [error*sum(abs(_exact(w)) for w in row) for row in contrasts]
            intervals.append([(a-r, b+r) for (a, b), r in zip(box, radii, strict=True)])
        reports[c] = dict(cut_gap_lower_s2=estimates[0]["cut_gap_lower_s2"],
                          readout_error_m=[r["readout_error_m"] for r in estimates],
                          intervals_m=intervals)
    return {c: reports[c] for c in counts}
