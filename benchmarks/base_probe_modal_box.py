"""Freeze omitted P1 modal data and enclose the signed gate contribution."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np
from scipy.linalg import eigh

from os_physics.modal_gate_box import averages, clock_averages
from os_physics.project import run
from os_physics.solid_modes import _system
from .base_probe_gap import upward
from .base_probe_gate_holdout import COUNT, request


def study(bits=160, clock=False, ideal_grid=False):
    data = request(True)
    probe = data["relative_probes"]["side"]
    point, = run(data, "base_history")["relative_probes"]["side"]["candidates"]
    free, k, m, mass, _ = _system(**data["structure"])
    all_square, modes = eigh(k, m)
    square, vectors = all_square[COUNT:], modes[:, COUNT:]
    rigid = np.tile(np.eye(3), (len(mass)//3, 1))
    force = -np.asarray(data["base_m_s2"]) @ (vectors.T @ (mass[free] @ rigid)).T
    decay = data["mass_per_s"]+data["stiffness_s"]*square
    weights = np.zeros((len(mass)//3, 3))
    weights[point["vertices"]] = np.outer(point["weights"], probe["axis"])
    signed = weights.ravel()[free] @ vectors
    if clock or ideal_grid:
        contrasts = np.vstack((np.eye(5), [0, -1, 1, 0, 0]))
        box = clock_averages(square, decay, signed, data["times_s"], force, probe["windows_s"],
                             probe["readout"]["tau_s"], bits=bits, offset_s=(0, Q(1, 50000)),
                             rate=(Q(9999, 10000), Q(10001, 10000)), contrasts=contrasts)
        low, high = box.pop()
        report = dict(bits=bits, omitted=len(square), offset_us=[0, 20], rate_ppm=[-100, 100],
                      third_minus_second_m=[-upward(-low), upward(high)],
                      signed_tail_m=[[-upward(-a), upward(b)] for a, b in box])
        if ideal_grid:
            from os_physics.modal_pencil import tail_error
            from .base_probe_pencil import ideal

            exact_k, exact_m = ideal(data["structure"])
            grid = np.ix_(free, free)
            # Nominal decimal pulse. Include inertia coupling to the fixed base.
            base = np.vectorize(lambda x: Q(str(x)), otypes=[object])(data["base_m_s2"])
            loads = -base @ (exact_m[free] @ rigid.astype(int).astype(object)).T
            # At y=.073 and z=.056 the barycentric weights are .81,.07,.12.
            read = np.zeros(weights.shape, dtype=object)
            read[[41, 47, 71]] = np.outer([Q(81, 100), Q(7, 100), Q(12, 100)],
                                          [0, Q(4, 5), Q(3, 5)])
            bound = tail_error(exact_m[grid], exact_k[grid], all_square, modes, COUNT,
                               data["times_s"], loads, read.ravel()[free], force, signed,
                               decay, mass_per_s=20, stiffness_s=Q(1, 10000))
            error = bound["readout_error_m"]
            report.update(readout_error_m=upward(error),
                          ideal_third_minus_second_m=[-upward(2*error-low), upward(high+2*error)],
                          ideal_tail_m=[[-upward(error-a), upward(b+error)] for a, b in box])
        return report
    bounds = averages(square, decay, signed, data["times_s"], force, probe["windows_s"],
                      probe["readout"]["tau_s"], bits=bits)
    tail = point["truncation"]
    rows = []
    for (low, high), c, radius in zip(bounds, tail["coherent_correction_m"],
                                       tail["coherent_remainder_m"], strict=True):
        rows.append(dict(signed_tail_m=[-upward(-low), upward(high)],
                         dyadic_width_m=upward(high-low),
                         contained=bool(Q(c)-Q(radius) <= low <= high <= Q(c)+Q(radius)),
                         excludes_zero=bool(low > 0 or high < 0)))
    return dict(bits=bits, omitted=len(square), gates=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=160)
    parser.add_argument("--clock", action="store_true")
    parser.add_argument("--ideal-grid", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
