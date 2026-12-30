"""Separate changing bulk damping, remeshing and their interaction at fixed patches."""
import argparse
import json

import numpy as np

from .fixture_sensors import compare


def interaction(first, second):
    """Difference of complex increments in m/N, ordered by frequency and patch."""
    for key in ("frequency_Hz", "top_rectangles_m", "reverse_z"):
        if first[key] != second[key]:
            raise ValueError("use identical frequency, patch and orientation settings")

    if not all(0 < first[k] < np.inf and 0 <= second[k] < np.inf
               for k in ("alpha_per_s", "beta_s")):
        raise ValueError("need positive nominal and nonnegative changed losses")

    def complex_array(x, prefix=""):
        shape = (len(first["frequency_Hz"]), len(first["top_rectangles_m"]))
        if prefix:
            shape += (2,)
        real, imag = (np.asarray(x[prefix+k]) for k in ("real_m_N", "imag_m_N"))
        if real.shape != shape or imag.shape != shape:
            raise ValueError("inconsistent response dimensions")
        return real+1j*imag

    def pack(x):
        return dict(real=x.real.tolist(), imag=x.imag.tolist(), magnitude=np.abs(x).tolist())

    increments = {}
    rows = {}
    for grid in ("base", "refined"):
        a, b = first[grid], second[grid]
        for run in (a, b):
            for layer in (run, run.get("direct", {})):
                if "unresolved" in layer:
                    return dict(unresolved=layer["unresolved"], grid=grid)
        old, new = a["direct"], b["direct"]
        baseline = complex_array(old)
        delta = complex_array(new)-baseline
        increments[grid] = delta
        tangent = complex_array(old, "sensitivity_")
        fractions = [second[key]/first[key]-1 for key in ("alpha_per_s", "beta_s")]
        rows[grid] = dict(change=pack(delta), linear_remainder=pack(delta-tangent @ fractions))
    return dict(grids=rows, interaction_m_N=pack(increments["refined"]-increments["base"]))


def study(frequencies, alpha_scale=1., beta_scale=.5, reverse_z=False):
    if (not all(0 <= s < np.inf for s in (alpha_scale, beta_scale))
            or not len(frequencies) or not all(0 <= f < np.inf for f in frequencies)):
        raise ValueError("use nonnegative finite scales and frequencies")

    def solve(a, b):
        return compare([6, 12], frequencies, 635.18*a, 1.02558e-6*b,
                       reverse_z=reverse_z, full=True, patches=True)

    first, second = solve(1., 1.), solve(alpha_scale, beta_scale)
    return dict(nominal=first, changed=second, comparison=interaction(first, second))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--frequencies", type=float, nargs="+", default=[10000., 20000.])
    p.add_argument("--alpha-scale", type=float, default=1.)
    p.add_argument("--beta-scale", type=float, default=.5)
    p.add_argument("--reverse-z", action="store_true")
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
