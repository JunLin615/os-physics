"""Thermal history carried by two uniformly sliding slabs on a periodic interface."""
import json
import math

import numpy as np

from .release_rejoin import history


def response(a, b, duration_s, wave_rad_m, source_m_s, divisions, velocity_a, velocity_b):
    """Lab cosine+i*sine surface rises at cutoff, K per J/m² of prescribed heat."""
    if not 0 < duration_s < math.inf:
        raise ValueError("positive duration required")
    step = (duration_s, velocity_a, velocity_b, source_m_s, (2/duration_s, 0.))
    return history(a, b, wave_rad_m, divisions, [step])[0]["surface_K"]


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
