"""Separate sampling and endpoint changes in a prescribed ramp sensitivity."""
import argparse
import json

import numpy as np
from scipy.interpolate import CubicHermiteSpline

from .fixture_dynamic import exposure
from .fixture_ramp_direction import check


def mean(rows, gate):
    """Use all stored displacements and velocities, including after decimation."""
    t, angle, rate = np.asarray([[row["time_s"], row["tilt_nrad"], row["tilt_rate_nrad_s"]]
                                 for row in rows]).T
    if not t[0] <= gate[0] < gate[1] <= t[-1]:
        raise ValueError("exposure outside trace")
    spline = CubicHermiteSpline(t, angle, rate, extrapolate=False)
    return float(spline.integrate(*gate)/(gate[1]-gate[0]))


def split(coarse, fine, gate):
    """Signed fine minus coarse, using only shared times for the propagation term."""
    n = len(coarse)-1
    if n < 1 or len(fine)-1 <= n or (len(fine)-1) % n:
        raise ValueError("nested time grids required")
    sampled = fine[::(len(fine)-1)//n]
    if any(x["time_s"] != y["time_s"] for x, y in zip(coarse, sampled, strict=True)):
        raise ValueError("shared times must match")
    a, b, c = (mean(rows, gate) for rows in (coarse, sampled, fine))
    anchored = exposure(sampled, *gate)
    return dict(coarse_steps=n, fine_steps=len(fine)-1, coarse_nrad_K=a, shared_nrad_K=b,
                fine_nrad_K=c, endpoints_nrad_K=b-a, sampling_nrad_K=c-b,
                total_nrad_K=c-a, shared_anchor_minus_hermite_nrad_K=anchored["mean_nrad"]-b,
                shared_endpoint_mismatch_nrad_K=anchored["endpoint_mismatch_nrad"],
                coarse_anchor_minus_hermite_nrad_K=exposure(coarse, *gate)["mean_nrad"]-a,
                fine_anchor_minus_hermite_nrad_K=exposure(fine, *gate)["mean_nrad"]-c)


def study(steps=8, levels=3, gate=(5.e-7, 1.5e-6)):
    if (type(steps) is not int or steps < 1 or type(levels) is not int or levels < 2
            or not 0 <= gate[0] < gate[1] <= 6.e-6):
        raise ValueError("positive steps, at least two levels and a covered gate required")
    out = dict(gate_s=gate, pairs=[])
    old = None
    for i in range(levels):
        count = steps*2**i
        rows = []
        result = check(count, checks=(), trace=rows)
        if "unresolved" in result:
            return dict(out, unresolved=result["unresolved"], failed_steps=count)
        if old is not None:
            out["pairs"].append(split(old, rows, gate))
        old = rows
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--steps", type=int, default=8)
    p.add_argument("--levels", type=int, default=3)
    p.add_argument("--gate", type=float, nargs=2, default=(5.e-7, 1.5e-6))
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
