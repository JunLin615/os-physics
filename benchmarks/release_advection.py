"""Thermal history carried by two uniformly sliding slabs on a periodic interface."""
import json
import math

import numpy as np
from scipy.linalg import expm, solve

from .release_modes import _system


def response(a, b, duration_s, wave_rad_m, source_m_s, divisions, velocity_a, velocity_b):
    """Lab cosine+i*sine surface rises at cutoff, K per J/m² of prescribed heat."""
    if not all(math.isfinite(v) for v in (velocity_a, velocity_b)):
        raise ValueError("finite velocities required")
    K, M, front, fractions = _system(a, b, duration_s, wave_rad_m, source_m_s, divisions)
    n = len(K)
    # Follow the source. For exp(-iqx), material transport adds +iqv.
    phase = wave_rad_m*duration_s
    drift = np.empty(n)
    drift[:front[1]] = velocity_a-source_m_s
    drift[front[1]:] = velocity_b-source_m_s
    # Last two states are the affine envelope and a constant, both
    # initially one. Time runs from 0 to 1. Temperatures start at zero.
    A = np.zeros((n+2, n+2), complex)
    A[:n, :n] = -duration_s*solve(M, K, assume_a="pos")
    A[np.arange(n), np.arange(n)] += 1j*phase*drift
    load = np.zeros(n)
    load[front] = 2*fractions
    A[:n, n] = solve(M, load, assume_a="pos")
    A[n, n+1] = -1.
    return expm(A)[front, n:].sum(axis=1)*np.exp(1j*phase*source_m_s)


if __name__ == "__main__":
    a = (9., 1e6, .0001, 3e-5, "fixed")
    b = (1., 1e6, .0001, 1e-5, "fixed")
    for n in (16, 32, 64, 128):
        for speed in (0., .5, 1.):
            values = response(a, b, .001, math.tau/.001, 1., n, 0., speed)
            print(json.dumps(dict(divisions=n, speed_b_m_s=speed,
                                  amplitudes_K=(.125*abs(values)).tolist(),
                                  peaks_um=((np.angle(values)/math.tau % 1)*1000).tolist()),
                             allow_nan=False))
