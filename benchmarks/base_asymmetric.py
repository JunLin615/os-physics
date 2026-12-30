"""Optimize the clocks for a pair of unequal active areas on the Q2 support."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from .base_critical import support
from .base_factor import Elastic, _weights, real
from .base_hex import _trace, assemble
from .base_matrix import taylor
from .base_rates import bound
from .base_sync import _propagate
from .base_time_bound import account_time


def study(divisions=2, z_m=(.075, .095), offset_s=.001, ppm=2000., *,
          transverse=None, time_guard_rad=None):
    """Use 2*divisions longitudinal cells and optionally two transverse counts.

    A nonnegative time_guard_rad enables the all-mode panel comparison.
    """
    boxes = dict(first=(.08, .1, *z_m), second=(-.01, .01, *z_m))
    rows, weights = _weights(divisions, boxes, {"second"}, transverse=transverse)
    _, _, times, drive, tau = support(1)
    damping = 216.83874299135
    traces, chords = [], []
    for i, (name, box) in enumerate(boxes.items()):
        m, k, load, w, _, order = assemble(divisions, bounds_m=box, allow_partial=i == 1,
                                          return_permutation=True, transverse=transverse)
        chords.append(w)
        rows[name]["weight_error_per_m"] = float(abs(w[order]-weights[i]).max())
        traces.append(_trace(m, k, load, w, times, drive, damping, tau))
    (a, first), (b, second) = traces
    # Only the first signal occurs in window one, and the second in window two.
    # Union knots would insert nearly coincident, irrelevant steps in each.
    gap = .0105
    if offset_s+.0145*ppm*1e-6 >= .004:
        raise ValueError("use disjoint trigger windows")
    knots = np.r_[a[a < gap], gap, b[b > gap]]
    result = bound(knots, first, offset_s, ppm, second=second)
    if time_guard_rad is not None:
        square, modes = eigh(k.toarray(), m.toarray())
        if square[0] <= 0:
            raise ValueError("check clamping")
        force = -drive @ load.T @ modes

        def reference(chord):
            projection = chord @ modes
            return lambda samples: _propagate(square, projection, force, times, samples,
                                              damping, tau, True)

        windows, allowance = account_time(result, knots, times, first, reference(chords[0]),
                                         time_guard_rad, second=(second, reference(chords[1])))
        result.update(windows=windows, time_bound_rad=allowance, time_guard_rad=time_guard_rad)
    samples = [[.0065, .0145]]
    for key in ("minimum", "maximum"):
        samples.extend([result[key]["samples_s"], result[key]["independent_samples_s"]])
    action = Elastic(divisions, transverse=transverse)
    ny, nz = (divisions, divisions) if transverse is None else transverse
    result["cells"] = [2*divisions, ny, nz]
    out = taylor(action, action.base, weights, times, drive, damping, tau,
                 np.ravel(samples), .00005, 32)
    if np.finfo(real).nmant <= 52 or not np.isfinite(out).all():
        raise ArithmeticError("need finite extended precision propagation")
    values = out[::2, 0]-out[1::2, 1]
    for i, key in enumerate(("minimum", "maximum")):
        row = result[key]
        row["taylor_rad"] = float(values[1+2*i])
        row["independent_taylor_rad"] = float(values[2+2*i])
    return dict(divisions=divisions, sensors=rows, nominal_rad=float(values[0]), **result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=2)
    parser.add_argument("--transverse", nargs=2, type=int, metavar=("NY", "NZ"))
    parser.add_argument("--time-guard-rad", type=float)
    parser.add_argument("--z-m", nargs=2, type=float, default=(.075, .095))
    parser.add_argument("--offset-s", type=float, default=.001)
    parser.add_argument("--ppm", type=float, default=2000.)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
