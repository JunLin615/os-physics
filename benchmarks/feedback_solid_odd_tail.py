"""Bracket omitted cosine effects on odd gain at fixed cell temperatures and slopes."""
import argparse
import json

import numpy as np

from .feedback_solid import L, absorb
from .feedback_solid_film import _scan, kernel


def remainder(m, modes, width=.16, *, odd_x=True, odd_y=False):
    """PSD upper matrix for the missing parity-selected thermal impedance."""
    if (type(m) is not int or m < 1 or type(modes) is not int or modes < m
            or not 0 < width <= 1):
        raise ValueError("positive grid, modes >= m, width in (0,1] required")
    a = width/(2*m)
    center = a*(np.arange(m)[:, None]+.5)
    odd = 2*np.arange(modes)+1
    even = 2*np.arange(modes+1)
    x = np.sqrt(2.)*np.sin(np.pi*center*odd)*np.sinc(a*odd/2)
    y = np.sqrt(2.)*np.cos(np.pi*center*even)*np.sinc(a*even/2)
    y[:, 0] = 1.
    # Each normalized parity-extended cell indicator has squared norm
    # m/width along one axis. Distinct cells have disjoint supports.
    odd_gram, even_gram = x @ x.T, y @ y.T
    retained = np.kron(odd_gram if odd_x else even_gram, odd_gram if odd_y else even_gram)
    missing = (m/width)**2*np.eye(m*m)-retained
    return missing/(100.*L*m*m*np.pi*(2*modes+1))


def gain(factor, slope):
    """Largest nonnegative static gain, clipping an all-negative spectrum to zero."""
    return max(0., float(np.linalg.eigvalsh((factor.T*slope) @ factor)[-1]))


def compare(m, modes=128, h=.0001):
    if not 0 < h < 1:
        raise ValueError("positive derivative step below one kelvin required")
    tail = remainder(m, modes)
    odd = kernel(m, modes, odd_x=True)
    lower, upper = [np.linalg.cholesky(g) for g in (odd, odd+tail)]
    rows = _scan(kernel(m, modes), m, modes, np.arange(1., 24., .25), 4.)["rows"]
    for r in rows:
        if "unresolved" in r:
            continue
        try:
            T = np.array(r["temperature_K"])
            power, angle = np.full(len(T), r["incident_W"]), np.zeros_like(T)
            d = (absorb(power, angle, T+h)-absorb(power, angle, T-h))/(2*h)
            r.update(gain_lower=gain(lower, d), gain_upper=gain(upper, d))
        except (ValueError, np.linalg.LinAlgError) as exc:
            r["gain_unresolved"] = str(exc)
    return dict(m=m, modes=modes, h_K=h, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m", nargs="+", type=int, default=[2, 4, 6])
    parser.add_argument("--modes", type=int, default=128)
    parser.add_argument("--h", type=float, default=.0001)
    args = parser.parse_args()
    for m in args.m:
        try:
            row = compare(m, args.modes, args.h)
        except (ValueError, np.linalg.LinAlgError) as exc:
            row = dict(m=m, modes=args.modes, unresolved=str(exc))
        print(json.dumps(row, allow_nan=False))
