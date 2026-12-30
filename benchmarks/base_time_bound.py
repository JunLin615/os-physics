"""Uniform time-integration discrepancy for synchronized synthetic readings."""
import argparse
import json
from math import factorial

import numpy as np

from .base_continuous import trace
from .base_critical import support
from .base_rates import bound
from .base_sync import filtered_modes


def discrepancy(cuts, signal, reference, guard_rad):
    """Compare degree-seven pieces to a smooth reference on each panel.

    reference returns the samples and one absolute eighth derivative bound
    per panel. The guard covers floating error in the final panel bounds.
    """
    cuts = np.asarray(cuts, float)
    if (cuts.ndim != 1 or len(cuts) < 2 or not np.all(np.diff(cuts) > 0)
            or not np.isfinite(cuts).all() or not 0 <= guard_rad < np.inf):
        raise ValueError("need finite increasing panel cuts and nonnegative guard")
    widths = np.diff(cuts)
    angles = np.pi*(np.arange(8)+.5)/8
    grid = cuts[:-1, None]+widths[:, None]*(1-np.cos(angles))/2
    if (np.any(np.diff(grid, axis=1) <= 0) or np.any(grid[:, 0] <= cuts[:-1])
            or np.any(grid[:, -1] >= cuts[1:])):
        raise ValueError("panel too narrow to resolve Chebyshev nodes")
    values, eighth = reference(grid.ravel())
    eighth = np.asarray(eighth, float)
    if (np.shape(values) != (grid.size,) or eighth.shape != widths.shape
            or not np.all(eighth >= 0)):
        raise ValueError("need one value per node and one derivative bound per panel")
    delta = (np.asarray(signal(grid.ravel()))-values).reshape(grid.shape)
    # Interpolate the discrepancy at the eight roots of T8. Absolute
    # coefficient sum bounds its degree-seven interpolant on the full panel.
    coefficients = delta @ np.cos(np.outer(angles, np.arange(8)))/4
    coefficients[:, 0] /= 2
    polynomial = np.sum(abs(coefficients), axis=1)
    # Monic nodal polynomial = h^8 T8(1-2x)/2^15 on a panel of width h.
    remainder = (widths**8/(2**15*factorial(8)))*eighth
    total = polynomial+remainder+guard_rad
    if not np.isfinite(total).all():
        raise ValueError("nonfinite time comparison")
    worst = int(np.argmax(total))
    return dict(panels=len(widths), window_s=[cuts[0], cuts[-1]],
                max_sample_rad=float(abs(delta).max()),
                max_polynomial_rad=float(polynomial.max()),
                max_eighth_rad_s8=float(eighth.max()),
                max_remainder_rad=float(remainder.max()),
                worst_panel_s=cuts[worst:worst+2].tolist(), bound_rad=float(total[worst]))


def study(divisions=2, mass_per_s=216.83874299135, offset_s=.001, ppm=2000.,
          guard_rad=1e-14, time_guard_rad=1e-14):
    _, knots, signal = trace(divisions, mass_per_s)
    report = bound(knots, signal, offset_s=offset_s, ppm=ppm, guard_rad=guard_rad)
    structure, weights, times, drive, tau = support(divisions)

    def modal(samples):
        return filtered_modes(structure, times, drive, samples, mass_per_s,
                              weights, tau, return_eighth=True)

    windows, allowance = account_time(report, knots, times, signal, modal, time_guard_rad)
    return dict(divisions=divisions, mass_per_s=mass_per_s, time_guard_rad=time_guard_rad,
                windows=windows, time_bound_rad=allowance, **report)


def account_time(report, knots, times, signal, modal, time_guard_rad, *, second=None):
    """Expand both clock extrema in place for the window-wise discrepancies."""
    vertices = np.array(report["vertices_s"])
    windows = []
    channels = [(signal, modal), (signal, modal) if second is None else second]
    for start, end, (trace_fn, reference_fn) in zip(vertices.min(axis=0), vertices.max(axis=0), channels):
        cuts = np.unique(np.r_[knots, times, start, end])
        cuts = cuts[(cuts >= start) & (cuts <= end)]

        def reference(samples):
            values, bounds = reference_fn(samples)
            return values, bounds[np.searchsorted(times[1:], cuts[1:])]

        windows.append(discrepancy(cuts, trace_fn, reference, time_guard_rad))
    allowance = sum(row["bound_rad"] for row in windows)
    for key in ("minimum", "maximum"):
        for prefix in ("", "independent_"):
            if prefix+"range_rad" in report[key]:
                a, b = report[key][prefix+"range_rad"]
                report[key][prefix+"time_adjusted_rad"] = [a-allowance, b+allowance]
    return windows, allowance


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=2)
    parser.add_argument("--mass-per-s", type=float, default=216.83874299135)
    parser.add_argument("--offset-s", type=float, default=.001)
    parser.add_argument("--ppm", type=float, default=2000.)
    parser.add_argument("--guard-rad", type=float, default=1e-14)
    parser.add_argument("--time-guard-rad", type=float, default=1e-14)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
