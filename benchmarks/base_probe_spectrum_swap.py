"""Swap ordered Ritz spectra at fixed projections in the fourth-pulse comparison."""
import argparse
import json

import numpy as np

from .base_probe_cross_replay import prepare, study as propagate
from .base_probe_reversal import patch_system, patch_project


def study(first, second, *, low=5, high=7, count=172):
    def modes(p, cut):
        return patch_project(patch_system(p), first[f"square_{p}"], first[f"vectors_{p}"], cut)

    fixed = prepare(low, high, count, resolver=modes)
    separation = []
    for degree in (low, high):
        name = f"square_{degree}"
        x, y = first[name], second[name]
        if x.shape != y.shape or not all(np.isfinite(v).all() and np.all(v > 0) and
                                          np.all(np.diff(v) >= 0) for v in (x, y)):
            raise ValueError("require matching finite ordered positive spectra")
        gaps = np.minimum(np.diff(x), np.diff(y))
        differences = np.abs(y-x)
        # This flags near neighbors only. Eigenvectors need not match between solves.
        separation.append(dict(degree=degree, min_gap_per_s2=float(gaps.min()),
                               cut_gap_per_s2=float(gaps[count-1]) if degree == low else None,
                               max_change_per_s2=float(differences.max()),
                               max_relative_change=float((differences/x).max()),
                               close_pairs=int(np.count_nonzero(
                                   gaps <= differences[1:]+differences[:-1]))))
    results = []
    for key in (None, low, high, "both"):
        data = dict(fixed)
        for degree, prefix, n in ((low, "retained", count), (high, "full", None)):
            if key in (degree, "both"):
                x = second[f"square_{degree}"][:n]
                data[prefix+"_square"] = x
                data[prefix+"_damping"] = 20+.0001*x
        report = propagate(data, [0., 398.3])
        results.append(dict(replaced=key, report=report))
    return dict(separation=separation, scenarios=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first")
    parser.add_argument("second")
    args = parser.parse_args()
    with np.load(args.first, allow_pickle=False) as one, np.load(args.second, allow_pickle=False) as two:
        print(json.dumps(study(one, two), allow_nan=False))
