"""Reassemble patch matrices and projects, optionally using a frozen eigenbasis."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from .base_probe_cross_replay import fingerprint, prepare, study
from .base_probe_reversal import patch_project, patch_system


def compare(saved=None, *, low=5, high=7, count=172):
    arrays = {}
    hashes = {}

    def modes(p, cut):
        system = patch_system(p)
        hashes[p] = {name: fingerprint({name: a}) for name, a in system.items()}
        n = len(system["mass"])
        values, vectors = f"square_{p}", f"vectors_{p}"
        if saved is None:
            square, basis = eigh(system["stiffness"], system["mass"])
        else:
            square, basis = saved[values], saved[vectors]
            if (square.shape != (n,) or basis.shape != (n, n)
                    or not all(a.dtype == np.float64 and np.isfinite(a).all()
                               for a in (square, basis))
                    or np.any(np.diff(square) < 0)):
                raise ValueError("expected complete finite ordered eigenpairs")
        arrays[values], arrays[vectors] = square, basis
        return patch_project(system, square, basis, cut)

    data = prepare(low, high, count, resolver=modes)
    report = study(data, [0., 398., 398.3, 399.])
    report.update(system_sha256=hashes, eigenpairs_sha256=fingerprint(arrays),
                  modal_sha256={name: fingerprint({name: v}) for name, v in data.items()})
    return report, arrays


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    paths = parser.add_mutually_exclusive_group(required=True)
    paths.add_argument("--write")
    paths.add_argument("--read")
    args = parser.parse_args()
    if args.read:
        with np.load(args.read, allow_pickle=False) as source:
            result, _ = compare(source)
    else:
        result, archive = compare()
        with open(args.write, "xb") as output:
            np.savez(output, **archive)
    print(json.dumps(result, allow_nan=False))
