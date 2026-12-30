"""Replay the finite displacement difference on two saved contact histories."""
import numpy as np
from scipy.sparse.linalg import splu

from .fixture_dynamic import exposure


def contact_return(trace, penetration, reference, changed):
    """Extra load when the changed contact matrix acts on the increment."""
    return trace.T @ ((reference-changed) @ penetration)


def propagate(mass, endpoints, change, probe, dt, gate):
    """Two columns for the initial change and the saved contact load change."""
    if not endpoints or not 0 < dt < np.inf:
        raise ValueError("positive time step and endpoint records required")
    b, c = dt/2, (dt/2)**2
    u = np.column_stack((change, np.zeros_like(change)))
    v, a = np.zeros_like(u), np.zeros_like(u)
    rows = dict(initial=[], contact=[], combined=[])

    def save(i):
        tilt, rate = probe @ u, probe @ v
        for key, x, y in zip(rows, (*tilt, tilt.sum()), (*rate, rate.sum()), strict=True):
            rows[key].append(dict(time_s=i*dt, tilt_nrad=x, tilt_rate_nrad_s=y))

    save(0)
    for i, (k, d, force) in enumerate(endpoints, 1):
        trial = u+dt*v+c*a
        speed = v+b*a
        rhs = -k @ trial-d @ speed
        rhs[:, 1] += force
        a = splu((mass+b*d+c*k).tocsc()).solve(rhs)
        u, v = trial+c*a, speed+b*a
        save(i)
    return dict(traces=rows, windows={k: exposure(r, *gate) for k, r in rows.items()},
                max_return_N=max(float(np.max(abs(force))) for _, _, force in endpoints))
