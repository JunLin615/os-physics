"""Locate sampled and bracketed extrema of the driven fixture patch compliance."""
import argparse
from functools import lru_cache
import json

import numpy as np
from scipy.optimize import brentq
from scipy.sparse.linalg import splu

from .fixture_sensors import fit, footprints, study


def scan(field, drive, frequencies, alpha, beta):
    """Drive and observe the same real free-DOF row on a fixed tangent."""
    mass = field["mass_free"]
    damping = alpha*mass+beta*field["bulk_free"]
    drive, grid = np.asarray(drive, float), np.asarray(frequencies, float)
    if (grid.ndim != 1 or len(grid) < 2 or not np.isfinite(grid).all() or grid[0] < 0
            or not (np.diff(grid) > 0).all() or drive.shape != (mass.shape[0],)
            or not np.isfinite(drive).all() or not np.any(drive)
            or not 0 <= alpha < np.inf or not 0 <= beta < np.inf):
        raise ValueError("check drive, damping and increasing nonnegative frequencies")

    @lru_cache(None)
    def evaluate(f):
        w = 2*np.pi*f
        matrix = field["tangent_free"]-w*w*mass+1j*w*damping
        lu = splu(matrix.tocsc())
        q = lu.solve(drive)
        # Differentiate D q = drive with respect to frequency in Hz.
        dq = lu.solve(2*np.pi*(2*w*(mass @ q)-1j*(damping @ q)))
        h, dh = drive @ q, drive @ dq
        slope = 2*(h.conjugate()*dh).real
        if not np.isfinite([h, dh, slope]).all():
            raise ArithmeticError("nonfinite response")
        return dict(frequency_Hz=f, real_m_N=h.real, imag_m_N=h.imag, magnitude_m_N=abs(h),
                    squared_slope_m2_N2_Hz=slope, residual_N=np.linalg.norm(matrix @ q-drive))

    def slope(f):
        return evaluate(f)["squared_slope_m2_N2_Hz"]

    samples, extrema, failures = [], [], []
    for f in grid:
        try:
            samples.append(evaluate(f))
        except (RuntimeError, ArithmeticError) as exc:
            samples.append(dict(frequency_Hz=f, unresolved=str(exc)))
    for a, b in zip(samples, samples[1:]):
        if alpha == beta == 0 or "unresolved" in a or "unresolved" in b:
            continue
        lo, hi = a["frequency_Hz"], b["frequency_Hz"]
        if np.sign(slope(lo))*np.sign(slope(hi)) < 0:
            try:
                f = brentq(slope, lo, hi, xtol=1.e-6)
                extrema.append(dict(evaluate(f), bracket_Hz=[lo, hi]))
            except (ValueError, RuntimeError, ArithmeticError) as exc:
                failures.append(dict(bracket_Hz=[lo, hi], unresolved=str(exc)))
    result = dict(alpha_per_s=alpha, beta_s=beta, samples=samples, extrema=extrema,
                  failed_brackets=failures, evaluations=evaluate.cache_info().currsize)
    if failures or any("unresolved" in r for r in samples):
        return dict(result, unresolved="incomplete frequency scan")
    if alpha == beta == 0:
        return dict(result, unresolved="undamped poles may occur between samples")
    return dict(result, largest_candidate=max(samples+extrema, key=lambda r: r["magnitude_m_N"]))


def fixture(factor, frequencies):
    run = study("P1", 2, 2, factor, factor, trilinear=True, heater_W=1.e-5,
                include_temperature=True, cut_order=12)
    field = {}
    modes = fit(run, [1, 2], [0., 0.], 6, shapes=field)
    if not field:
        return modes
    patch = [.018, .020, 0., .004]
    row = np.zeros(len(field["vectors"]))
    row[2::3] = footprints(field, [patch])[0]
    drive = row[field["free"]]
    if not np.isclose(drive.sum(), 1., rtol=0., atol=1.e-14):
        raise ValueError("incomplete free patch")
    return dict(mechanical=run["mechanical"], top_rectangle_m=patch, modal_Hz=modes["frequency_Hz"],
                scans=[scan(field, drive, frequencies, 635.18, b) for b in (1.02558e-6, .51279e-6)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=9)
    args = parser.parse_args()
    for factor in (1, 2):
        print(json.dumps(fixture(factor, np.linspace(18000., 22000., args.samples)),
                         allow_nan=False), flush=True)
