"""Cover all shared TC2–TC3 separations and optionally enforce zero initial signal."""
import argparse
import json
from pathlib import Path

import numpy as np

from .fin_rates import SECOND, SHA256, floor, moments


def cover(records, k, shift_mm=1., cells=32, initial=None):
    if type(cells) is not int or cells < 1:
        raise ValueError("positive number of spacing cells required")
    edges = np.linspace(-2*shift_mm, 2*shift_mm, cells+1)
    rows = []
    for a, b in zip(edges, edges[1:]):
        fit = floor(records, k, shift_mm, spacing_change_mm=(a, b), initial=initial)
        rows.append(dict(spacing_mm=[7+a, 7+b], **fit))
    best = min(rows, key=lambda r: r["relaxed_floor_K"])
    return dict(shift_mm=shift_mm, cells=cells, constrain_initial=initial is not None,
                best=best, rows=rows)


def study(first, second, shift_mm=1., cells=32):
    data = np.vstack([moments(first, SHA256, 50.), moments(second, SECOND, 50.)])
    initial = np.array([np.loadtxt(path, delimiter=",", skiprows=1, usecols=(2, 3), max_rows=1)
                        for path in (first, second)])
    return dict(initial_K=initial.tolist(),
                initial_only_floor_K=float(np.ptp(initial, axis=0).max()/2),
                candidates=[dict(k_W_mK=k if np.isfinite(k) else "fast",
                                 cases=[cover(data, k, shift_mm, cells, start)
                                        for start in (None, initial)])
                            for k in (3.74382, 15., np.inf)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("--shift-mm", type=float, default=1.)
    parser.add_argument("--cells", type=int, default=32)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
