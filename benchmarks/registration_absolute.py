"""Fixed-clock Q2 pulse exposures, damping alternatives and mixed mesh changes."""
import argparse
from itertools import combinations
import json

import numpy as np
from scipy.sparse.linalg import eigsh

from .registration_axes import contrasts
from .registration_band import integrate, operators, project, readings, rescale, setup


def gates(centers_us, widths_us, lag_us):
    """Return paired near/far exposure edges in seconds, width first."""
    centers = np.asarray(centers_us, float)
    widths = np.asarray(widths_us, float)
    if centers.ndim != 1 or widths.ndim != 1 or not centers.size or not widths.size:
        raise ValueError("specify vectors of centers and widths")
    pairs = centers[:, None, None]+np.array([0., lag_us])[:, None]
    edges = pairs+widths[:, None, None, None]*np.array([-.5, .5])
    if not np.isfinite(edges).all() or edges.min() < 0 or np.any(np.diff(edges) <= 0):
        raise ValueError("use finite positive windows inside the history")
    return edges.reshape(-1, 2, 2)*1.e-6


def match(mass, stiff, damp):
    """Match first undamped mode's diagonal dissipation with C = alpha M."""
    start = np.random.default_rng(0).standard_normal(mass.shape[0])
    lam, vectors = eigsh(stiff, k=1, M=mass, sigma=0., v0=start)
    v = vectors[:, 0]
    alpha = (v @ (damp @ v))/(v @ (mass @ v))
    return float(alpha), float(np.sqrt(lam[0])/(2*np.pi))


def audit(n=1, modes=24, rates=(8192., 65536.), centers_us=(14., 100.),
          widths_us=(4., 20.), lag_us=2., steps=()):
    if type(n) is not int or n < 1 or type(modes) is not int or modes < 1:
        raise ValueError("use positive integer cell and mode counts")
    if not len(rates) or not all(0 < f < np.inf for f in rates):
        raise ValueError("use positive finite pulse frequencies")
    if len(set(steps)) != len(steps) or any(type(s) is not int or s < 8 or s % 8 for s in steps):
        raise ValueError("use distinct positive multiples of eight steps per period")
    windows = gates(centers_us, widths_us, lag_us)
    model, _ = setup(32, 128)
    # Keep the same material/environment coefficients even when n changes.
    reference = operators(model, [2]*3)
    alpha, frequency = match(*reference[:3])
    values, full, cells = {}, {}, {}
    for size in range(4):
        for axes in combinations("xyz", size):
            key = "".join(axes)
            xyz = [n+int(a in axes) for a in "xyz"]
            cells[key or "base"] = [4*xyz[0], *xyz[1:]]
            m, k, c, load, taps = reference if xyz == [2]*3 else operators(model, xyz)
            rows = []
            for damping in (c, alpha*m):
                ops = m, k, damping, load, taps
                matrix = project(*ops, modes)
                readings_by_rate = []
                for rate in rates:
                    scaled = rescale(matrix, rate)
                    pairs = windows*rate
                    readings_by_rate.append([readings(scaled, pair, [0.]) for pair in pairs])
                    if key == "xyz":
                        for count in steps:
                            raw = integrate(*ops, pairs, count, rate)
                            full.setdefault(str(count), []).append(raw)
                rows.append(readings_by_rate)
            values[key] = np.asarray(rows)
    terms = contrasts(values)
    return dict(cells=cells, modes=modes, rates_Hz=list(rates), gates_s=windows.tolist(),
                damping=["solid_stiffness", "mass"], pulse=["translation", "twist"],
                beta_s=model["stiffness_s"], alpha_per_s=alpha, matching_mode_Hz=frequency,
                projected_nrad={key or "base": val.tolist() for key, val in values.items()},
                contrasts_nrad=terms,
                mass_minus_solid_contrasts_nrad={key: (np.asarray(v[1])-v[0]).tolist()
                                                 for key, v in terms.items()},
                fine_full_minus_projected_nrad={
                    s: (np.reshape(v, values["xyz"].shape)-values["xyz"]).tolist()
                    for s, v in full.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=1)
    parser.add_argument("--modes", type=int, default=24)
    parser.add_argument("--rates", type=float, nargs="+", default=[8192., 65536.])
    parser.add_argument("--centers-us", type=float, nargs="+", default=[14., 100.])
    parser.add_argument("--widths-us", type=float, nargs="+", default=[4., 20.])
    parser.add_argument("--lag-us", type=float, default=2.)
    parser.add_argument("--steps", type=int, nargs="+", default=[])
    print(json.dumps(audit(**vars(parser.parse_args())), allow_nan=False))
