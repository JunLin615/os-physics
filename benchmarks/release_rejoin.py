"""Piecewise motion through release, separation and recontact on periodic slabs."""
import json
import math

import numpy as np
from scipy.linalg import expm, solve

from .release_modes import _system


def history(a, b, wave_rad_m, divisions, steps):
    """Carry a lab-frame cosine+i*sine temperature mode. Return each cutoff.

    Each step is (duration_s, velocity_a, velocity_b, source_m_s, power).
    None means separated. Otherwise power is two W/m² coefficients in a
    frame coinciding with the lab at this step's start and moving with the
    source. Coefficients are complex cosine+i*sine and interpolate linearly.
    """
    def storage(layer, field):
        # Integrate the P1 interpolant including the omitted fixed rear.
        total = field.sum()-.5*field[0]
        if layer[-1] == "insulated":
            total -= .5*field[-1]
        return total*(layer[1]*layer[2]/divisions)

    state = None
    rows = []
    for dt, va, vb, speed, power in steps:
        if not all(math.isfinite(v) for v in (va, vb)):
            raise ValueError("finite velocities required")
        K, M, front, fractions = _system(a, b, dt, wave_rad_m, speed, divisions,
                                         separated=power is None)
        n = len(K)
        if state is None:
            state = np.zeros(n, complex)
        load = np.zeros(n)
        if power is None:
            start = end = 0.
        else:
            start, end = power
            if not np.isfinite([start, end]).all():
                raise ValueError("finite affine power coefficients required")
            load[front] = fractions
        phase = wave_rad_m*dt
        drift = np.repeat([va-speed, vb-speed], [front[1], n-front[1]])
        A = np.zeros((n+2, n+2), complex)
        A[:n, :n] = -dt*solve(M, K, assume_a="pos")
        A[np.arange(n), np.arange(n)] += 1j*phase*drift
        A[:n, n] = dt*solve(M, load, assume_a="pos")
        A[n, n+1] = 1.
        evolved = expm(A) @ np.r_[state, start, end-start]
        state = evolved[:n]*np.exp(1j*phase*speed)
        rows.append(dict(surface_K=state[front], integral_J_m2=np.array(
            [storage(a, state[:front[1]]), storage(b, state[front[1]:])])))
    return rows


if __name__ == "__main__":
    a = (9., 1e6, .0001, 3e-5, "insulated")
    b = (1., 1e6, .0001, 1e-5, "insulated")
    for gap_speed in (0., .5, 1.):
        steps = [(.001, 0., 1., 1., (250., 0.)), (.001, 0., gap_speed, 0., None),
                 (.001, 0., 0., 0., (0., 0.))]
        mean = history(a, b, 0., 64, steps)
        oscillation = history(a, b, math.tau/.001, 64, steps)
        for index, (dc, ac) in enumerate(zip(mean, oscillation)):
            print(json.dumps(dict(speed_m_s=gap_speed, step=index,
                                  storage_J_m2=dc["integral_J_m2"].real.tolist(),
                                  origin_K=(dc["surface_K"]+ac["surface_K"]).real.tolist())))
