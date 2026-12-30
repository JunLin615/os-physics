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


def study(bits=160, clock=False):
    data = request(True)
    probe = data["relative_probes"]["side"]
    point, = run(data, "base_history")["relative_probes"]["side"]["candidates"]
    free, k, m, mass, _ = _system(**data["structure"])
    square, modes = eigh(k, m)
    square, vectors = square[COUNT:], modes[:, COUNT:]
    rigid = np.tile(np.eye(3), (len(mass)//3, 1))
    force = -np.asarray(data["base_m_s2"]) @ (vectors.T @ (mass[free] @ rigid)).T
    decay = data["mass_per_s"]+data["stiffness_s"]*square
    weights = np.zeros((len(mass)//3, 3))
    weights[point["vertices"]] = np.outer(point["weights"], probe["axis"])
    signed = weights.ravel()[free] @ vectors
    if clock:
        box = clock_averages(square, decay, signed, data["times_s"], force, probe["windows_s"],
                             probe["readout"]["tau_s"], bits=bits, offset_s=(0, Q(1, 50000)),
                             rate=(Q(9999, 10000), Q(10001, 10000)))
        return dict(bits=bits, omitted=len(square), offset_us=[0, 20], rate_ppm=[-100, 100],
                    signed_tail_m=[[-upward(-a), upward(b)] for a, b in box])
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
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
