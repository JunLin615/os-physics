"""Integrate positive signed P1 pressure area over a time window."""
import numpy as np
from scipy.integrate import quad


def _fraction(p):
    a, b, c = sorted(p)
    if c <= 0:
        return 0.
    if a >= 0:
        return 1.
    if b <= 0:
        return (c/(c-a))*(c/(c-b))
    # Complement of the small inactive triangle. Avoid cancellation near b=c=0.
    return b/(b-a) + (-a/(b-a))*(c/(c-a))


def duration(times, pressures, window):
    """Unit-area triangle. Split at every vertex crossing before quadrature."""
    total = error = 0.
    for t, u, p, q in zip(times, times[1:], pressures, pressures[1:]):
        start, end = max(t, window[0]), min(u, window[1])
        if start >= end:
            continue
        if min(p.min(), q.min()) >= 0 and max(p.max(), q.max()) > 0:
            total += end-start
            continue
        if max(p.max(), q.max()) <= 0:
            continue
        roots = [x/(x-y) for x, y in zip(p, q) if (x > 0) != (y > 0)]
        lo, hi = (start-t)/(u-t), (end-t)/(u-t)
        result = quad(lambda s: _fraction((1-s)*p+s*q), lo, hi,
                      points=roots, epsabs=1e-12*(hi-lo), epsrel=1e-10, full_output=True)
        if len(result) > 3:
            raise RuntimeError("area integration unresolved: " + result[3])
        total += (u-t)*result[0]
        error += (u-t)*result[1]
    return total, error


def history(times_s, signed_pressure_Pa, window_s, size):
    times, pressure, window = (np.asarray(v, float) for v in
                               (times_s, signed_pressure_Pa, window_s))
    if (times.ndim != 1 or len(times) < 2 or not np.isfinite(times).all()
            or np.any(np.diff(times) <= 0) or window.shape != (2,)
            or not times[0] <= window[0] < window[1] <= times[-1]
            or pressure.shape != (len(times), size) or not np.isfinite(pressure).all()):
        raise ValueError("need increasing times, signed pressure on A and a covered window")
    return times, pressure, window
