"""Compare Q2 models with the same delayed pair of physical exposure windows."""
import argparse
import json

import numpy as np

from .base_probe_sparse_patch import study


def envelope(offsets, values, tail, interpolation):
    # The causal tail allowance is nondecreasing with delay. Enclose each
    # entire clock interval by its endpoint values and its right-hand tail.
    lo = np.minimum(values[:-1], values[1:])-tail[1:]-interpolation
    hi = np.maximum(values[:-1], values[1:])+tail[1:]+interpolation
    low = int(np.argmin(values+tail))
    high = int(np.argmax(values-tail))
    return dict(min_range_m=[float(lo.min()), float(values[low]+tail[low])],
                max_range_m=[float(values[high]-tail[high]), float(hi.max())],
                min_witness_s=float(offsets[low]), max_witness_s=float(offsets[high]),
                nominal_m=float(values[np.argmin(np.abs(offsets))]),
                interpolation_m=float(interpolation))


def compare(base, fine, count=128, per_ms=100):
    if base >= fine:
        raise ValueError("increase the mesh count")
    rows = [study(n, count, check_cut=True, per_ms=per_ms) for n in (base, fine)]
    offsets = np.array(rows[0]["offsets_s"])
    values, tail, margin = [np.array([row[key] for row in rows])
                            for key in ("corrected_m", "window_bound_m", "interpolation_m")]
    result = dict(per_ms=per_ms, count=count, offsets_s=offsets[[0, -1]].tolist(),
                  meshes=[{k: row[k] for k in ("n", "dofs", "cut_check")} for row in rows])
    for name, weights in (("base", [1, 0]), ("fine", [0, 1]), ("fine_minus_base", [-1, 1])):
        result[name] = {}
        for reading, pair in (("first", [1, 0]), ("second", [0, 1]), ("second_minus_first", [-1, 1])):
            coeff = np.outer(weights, pair)
            delta = np.einsum("mij,mj->i", values, coeff)
            radius = np.einsum("mij,mj->i", tail, abs(coeff))
            result[name][reading] = envelope(offsets, delta, radius, np.sum(margin*abs(coeff)))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=int, default=3)
    parser.add_argument("--fine", type=int, default=4)
    parser.add_argument("--count", type=int, default=128)
    parser.add_argument("--per-ms", type=int, default=100)
    args = vars(parser.parse_args())
    try:
        result = compare(**args)
    except (ValueError, ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
        result = dict(args, unresolved=str(exc))
    print(json.dumps(result, allow_nan=False))
