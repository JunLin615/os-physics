"""Analytic slip times for a spring drive under constant patch pressures."""
import json

import numpy as np

from .shoe_stroke_history import history


def ramp(pressure_Pa, areas_m2, command_m, duration_s, drive_N_m, *,
         mu=.2, kt_Pa_m=1e12, initial_Pa=None):
    """Piecewise linear force versus imposed travel, starting in equilibrium."""
    p, a = np.asarray(pressure_Pa, float), np.asarray(areas_m2, float)
    initial = np.zeros_like(p) if initial_Pa is None else np.asarray(initial_Pa, float)
    if (p.ndim != 1 or not p.size or p.shape != a.shape or initial.shape != p.shape
            or any(not np.isfinite(v).all() for v in (p, a, initial))
            or min(p) <= 0 or min(a) <= 0 or np.any(abs(initial) > mu*p)
            or not all(0 < v < np.inf for v in
                       (abs(command_m), duration_s, drive_N_m, kt_Pa_m, mu))):
        raise ValueError("use positive areas, pressures and properties, nonzero ramp and admissible shear")
    # Work in the ramp direction. A patch can reach its forward cap
    # only once. The drive stretches by the force increment divided by K.
    sign = np.sign(command_m)
    length = abs(command_m)
    cap = mu*p
    yield_m = (cap-sign*initial)/kt_Pa_m
    order = np.argsort(yield_m)
    k = kt_Pa_m*a[order]
    locked = np.cumsum(k[::-1])[::-1]
    intervals = np.diff(np.r_[0., yield_m[order]])
    events = np.cumsum(intervals*(1+locked/drive_N_m))
    onset = np.empty_like(events)
    onset[order] = events
    # Integrate the external spring force over the imposed motion.
    edges = np.r_[0., events[events < length], length]
    slope = np.r_[locked, 0.][:len(edges)-1]
    dx = np.diff(edges)/(1+slope/drive_N_m)
    positions = np.r_[0., np.cumsum(dx)]
    force = sign*(a@initial)+np.r_[0., np.cumsum(slope*dx)]
    work = np.diff(edges)@(force[:-1]+force[1:])/2
    shear = sign*np.minimum(sign*initial+kt_Pa_m*positions[-1], cap)
    slip = np.maximum(positions[-1]-yield_m, 0.)
    loss = a@(cap*slip)
    spring = (force[-1]**2-force[0]**2)/(2*drive_N_m)
    stored = a@(shear**2-initial**2)/(2*kt_Pa_m)
    return dict(onset_s=[float(duration_s*v/length) if v <= length else None for v in onset],
                sliding_m2_s=float(duration_s*a@np.maximum(1-onset/length, 0.)),
                shear_Pa=shear.tolist(), travel_m=float(sign*positions[-1]),
                drive_work_J=float(work), dissipated_J=float(loss),
                residual_J=float(work-spring-stored-loss))


def compare(counts=(1, 2, 4, 8, 16, 32)):
    pressure = [1e6, 3e6]
    area = [3e-5, 7e-5]
    drive = 5e7
    command = 1.75e-6
    duration = .00125
    ref = ramp(pressure, area, command, duration, drive)
    rows = []
    for n in counts:
        u = np.linspace(0., 1., n+1)
        row = history([pressure]*(n+1), area, u*command, u*duration, drive_N_m=drive)
        rows.append(dict(intervals=n, loss_error_J=row["dissipated_J"]-ref["dissipated_J"],
                         sliding_error_m2_s=row["sliding_m2_s"]-ref["sliding_m2_s"]))
    return dict(analytic=ref, trials=rows)


if __name__ == "__main__":
    print(json.dumps(compare(), allow_nan=False))
