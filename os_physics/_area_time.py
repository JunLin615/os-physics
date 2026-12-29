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


def observe(requests, fields, stop, initial):
    """Finite sensors on the undeformed, clipped feedback surface."""
    from .overlap import solve

    if not isinstance(requests, dict) or not requests or "stop_surface" not in fields:
        raise ValueError("stop_windows needs named windows on a transient clipped P1 stop")
    patch = fields["stop_surface"]
    normal = np.asarray(stop["normal"], float)
    travel = np.asarray(initial["displacement_m"])[patch["nodes"]] @ (normal/np.linalg.norm(normal))
    first = stop["stiffness_N_m3"]*(travel-stop["gap_m"])
    values = [first.tolist()] + [r["stop_feedback"]["signed_pressure_Pa"]
                                 for r in fields["intervals"]]
    surface = dict(nodes_m=patch["points_m"], triangles=patch["faces"])
    result = {}
    for name, spec in requests.items():
        if (not isinstance(name, str) or not name.strip() or not isinstance(spec, dict)
                or set(spec) != {"frame", "nodes_m", "triangles", "window_s", "tolerance_m"}
                or spec["frame"] != patch["frame"]):
            raise ValueError("give named stop_windows with matching frame, nodes_m, triangles, "
                             "window_s and tolerance_m")
        b = dict(nodes_m=spec["nodes_m"], triangles=spec["triangles"])
        data = solve(patch["frame"], surface, b, tolerance_m=spec["tolerance_m"],
                     require_full=False, area_history=dict(times_s=fields["times_s"],
                     signed_pressure_Pa=values, window_s=spec["window_s"]))
        if data["b"]["uncovered_faces"]:
            raise ValueError(f"incomplete stop window coverage for {name}")
        result[name] = dict(data["area_history"], frame=patch["frame"],
                            plane_error_m=data["plane_error_m"], uncovered_m2=data["b"]["uncovered_m2"])
    return result


def _cuts(p, q):
    """Pressure zero at a vertex or both zero contours meeting on an edge."""
    roots = [x/(x-y) for x, y in zip(p.ravel(), q.ravel()) if (x > 0) != (y > 0)]
    for j in range(3):
        # Along each edge simultaneous zeros require equal endpoint ratios.
        a, b = p[:, j-1], p[:, j]
        da, db = q[:, j-1]-a, q[:, j]-b
        def det(x, y):
            return x[0]*y[1]-x[1]*y[0]
        coeff = [det(a,b), det(da,b)+det(a,db), det(da,db)]
        roots.extend(float(r.real) for r in np.polynomial.polynomial.polyroots(coeff)
                     if r.imag == 0 and 0 < r.real < 1)
    return roots


def common_duration(times, values, other_times, other, window):
    """Common positive area on one unit triangle with independent time grids."""
    from .overlap import _active

    knots = np.unique(np.r_[times, other_times, window])
    knots = knots[(knots >= window[0]) & (knots <= window[1])]
    fields = np.stack([np.column_stack([np.interp(knots, t, col) for col in arr.T])
                       for t, arr in ((times, values), (other_times, other))], axis=1)
    total = error = 0.
    for dt, p, q in zip(np.diff(knots), fields, fields[1:]):
        if np.any(np.maximum(p,q).max(axis=1) <= 0):
            continue
        if np.minimum(p,q).min() >= 0:
            total += dt
            continue
        cuts = _cuts(p, q)
        result = quad(lambda s: _active(*((1-s)*p+s*q))[2], 0., 1.,
                      points=cuts, epsabs=1e-11, epsrel=1e-9, full_output=True)
        if len(result) > 3:
            raise RuntimeError("common area integration unresolved: " + result[3])
        total += dt*result[0]
        error += dt*result[1]
    return total, error
