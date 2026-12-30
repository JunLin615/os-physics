"""Nominate common mode indices on two grids for independent transverse gains."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np

from os_physics.modal_reduction import drive_bands
from .base_probe_panel import problem
from .base_probe_ritz_time import reference


def response(mirror):
    """Nominal floating-point objective by drive by mode, for ranking only."""
    terms = []
    for drive in ((1, 0), (0, 1)):
        probe, _, _, _, _, _, square, _, times, _, _, force, projection, decay = problem(
            0, drive=drive, mirror=mirror)
        values = np.zeros((len(projection), 6, len(square)))
        for j in range(80, len(square)):
            v = reference(square[j:j+1], [1.], force[:, j:j+1], times,
                          probe["readout"]["tau_s"], np.ravel(probe["windows_s"]),
                          60, decay=decay[j:j+1])
            values[:, :, j] = np.outer(projection[:, j], np.asarray(v+[v[2]-v[1]], float))
        terms.append(values.reshape(-1, len(square)))
    return np.stack(terms, axis=1)


def study(exchanges):
    inputs = np.concatenate([response(""), response("z")])
    for swaps in exchanges:
        for domain in ("box", "ball"):
            trial = drive_bands(inputs, keep=120, prefix=80, width=1, quantum=Q(1, 10**17),
                                domain=domain, exchanges=swaps)
            yield dict(exchanges=swaps, domain=domain, **trial)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exchanges", type=int, nargs="+", default=[1])
    for row in study(**vars(parser.parse_args())):
        print(json.dumps(row, default=str), flush=True)
