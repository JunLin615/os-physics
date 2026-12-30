"""Cover sensor lag intervals while eliminating a common clock delay and gain."""
import argparse
import json

import numpy as np

from .base_probe_patch_bias import problem, ritz_grid, study as sparse
from .base_probe_patch_gain import covered, ranges


def study(n=4, p=5, count=128, per_ms=100, gain=(.99, 1.01), tolerance=1e-8,
          offset=.03707, shifts=(-.02, .02), band=(.0049, .0051), parts=4, slices=16):
    if (not 0 < gain[0] <= gain[1] < np.inf or not 0 <= tolerance < np.inf
            or not 0 < band[0] < band[1] < np.inf or type(parts) is not int or parts < 1
            or type(slices) is not int or slices < 1):
        raise ValueError("positive gain, increasing lag band, nonnegative tolerance and positive subdivisions required")
    q = sparse(n, count, check_cut=True, per_ms=per_ms)
    offsets = np.asarray(q["offsets_s"])
    indices, base = covered(offsets, offset, shifts)
    target = np.asarray(q["corrected_m"])[indices].ravel()
    tail = np.asarray(q["window_bound_m"])[indices].ravel()
    data = problem(p, (.07, .09, .05, .07), (0., 0.))

    def sample(lag):
        y, error = ritz_grid(data, offsets, per_ms, lag)
        return np.column_stack([y[base+(j-indices[0])] for j in indices]), np.tile(error, len(indices))

    knots = np.linspace(*band, parts+1)
    left, clock = sample(knots[0])
    dt = .001/per_ms
    survivors = []
    largest = np.zeros_like(clock)
    for a, b in zip(knots[:-1], knots[1:], strict=True):
        right, _ = sample(b)
        # Clock allowance is B dt²/8 for unfiltered window curvature B.
        # Exponential lag gives lag curvature <= E[X²] B = 2 B.
        interpolation = 2*clock*((b-a)/dt)**2
        largest = np.maximum(largest, interpolation)
        slope = right-left
        half = np.maximum(abs(slope[:-1]), abs(slope[1:]))/(2*slices)
        margin = (half+clock+interpolation).T
        for k in range(slices):
            center = left+((k+.5)/slices)*slope
            outer = ranges(offsets[base], center, target, gain, tolerance, tail, margin, 1)
            if outer:
                bounds = [float(a+(b-a)*j/slices) for j in (k, k+1)]
                survivors.append(dict(lag_s=bounds, outer_delay_s=outer))
        left = right
    return dict(n=n, p=p, count=count, per_ms=per_ms, gain=list(gain), tolerance_m=tolerance,
                offset_s=offset, shifts_s=list(shifts), lag_band_s=list(band), parts=parts,
                slices=slices, lag_interpolation_m=largest.tolist(), cut_check=q["cut_check"],
                covered_delay_s=offsets[base[[0, -1]]].tolist(), unresolved=survivors)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name, default in (("n", 4), ("p", 5), ("count", 128), ("per-ms", 100),
                          ("parts", 4), ("slices", 16)):
        parser.add_argument("--"+name, type=int, default=default)
    parser.add_argument("--gain", nargs=2, type=float, default=[.99, 1.01])
    parser.add_argument("--band", nargs=2, type=float, default=[.0049, .0051])
    parser.add_argument("--offset", type=float, default=.03707)
    parser.add_argument("--tolerance", type=float, default=1e-8)
    parser.add_argument("--shifts", type=float, nargs="+", default=[-.02, .02])
    args = vars(parser.parse_args())
    try:
        result = study(**args)
    except (ValueError, ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
        result = dict(args, error=str(exc))
    print(json.dumps(result, allow_nan=False))
