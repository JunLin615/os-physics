"""Compare three prism-compatible gain sectors after each cosine re-equilibration."""
import argparse
import json

import numpy as np

from .feedback_solid_film import _scan, kernel
from .feedback_solid import absorb
from .feedback_solid_odd_tail import gain, remainder


def exchange(m):
    """Orthonormal coordinates of the symmetric quadrant matrices."""
    i, j = np.triu_indices(m)
    basis = np.zeros((m*m, len(i)))
    columns = np.arange(len(i))
    basis[m*i+j, columns] = 1.
    basis[m*j+i, columns] = 1.
    return basis/np.linalg.norm(basis, axis=0)


def factors(m, modes):
    for key, ox, oy in (("even_even", False, False), ("odd_even", True, False),
                        ("odd_odd", True, True)):
        G = kernel(m, modes, odd_x=ox, odd_y=oy)
        tail = remainder(m, modes, odd_x=ox, odd_y=oy)
        U = exchange(m) if ox == oy else np.eye(m*m)
        low, high = [np.linalg.cholesky(U.T @ g @ U) for g in (G, G+tail)]
        yield key, U, low, high


def compare(m, modes, h=.0001):
    if not 0 < h < 1:
        raise ValueError("positive derivative step below one kelvin required")
    sectors = list(factors(m, modes))
    scan = _scan(kernel(m, modes), m, modes, np.arange(1., 24., .25), 4.)
    for row in scan["rows"]:
        if "unresolved" in row:
            continue
        try:
            t = np.asarray(row["temperature_K"]).reshape(m, m)
            # The parity decomposition uses exactly exchange-symmetric slopes.
            T = ((t+t.T)/2).ravel()
            power = np.full(len(T), row["incident_W"])
            angle = np.zeros_like(T)
            d = (absorb(power, angle, T+h)-absorb(power, angle, T-h))/(2*h)
            for key, U, low, high in sectors:
                slope = (U*U).T @ d
                row[key] = dict(lower=gain(low, slope), upper=gain(high, slope))
        except (ValueError, np.linalg.LinAlgError) as exc:
            row["gain_unresolved"] = str(exc)
    return dict(scan, h_K=h)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m", nargs="+", type=int, default=[2, 4, 6])
    parser.add_argument("--modes", nargs="+", type=int, default=[64, 128])
    args = parser.parse_args()
    for m in args.m:
        for modes in args.modes:
            try:
                row = compare(m, modes)
            except (ValueError, np.linalg.LinAlgError) as exc:
                row = dict(m=m, modes=modes, unresolved=str(exc))
            print(json.dumps(row, allow_nan=False))
