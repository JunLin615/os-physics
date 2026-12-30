"""Replay the finite displacement difference on two saved contact histories."""
import numpy as np
from scipy.sparse.linalg import splu

from .fixture_dynamic import exposure


def contact_return(trace, penetration, reference, changed):
    """Extra load when the changed contact matrix acts on the increment."""
    return trace.T @ ((reference-changed) @ penetration)


def propagate(mass, endpoints, change, probe, dt, gate, *, defects=None, motion=None):
    """Propagate initial, contact and optional saved equation defects."""
    if not endpoints or not 0 < dt < np.inf:
        raise ValueError("positive time step and endpoint records required")
    b, c = dt/2, (dt/2)**2
    u = np.column_stack((change, np.zeros_like(change)))
    rows = dict(initial=[], contact=[])
    if defects is not None:
        if len(defects) != len(endpoints):
            raise ValueError("one defect record per endpoint required")
        rows.update(balance=[], displacement=[], velocity=[])
        u = np.pad(u, ((0, 0), (0, 3)))
    rows["combined"] = []
    v, a = np.zeros_like(u), np.zeros_like(u)

    def save(i):
        if motion is not None:
            motion.append((u.sum(axis=1), v.sum(axis=1)))
        tilt, rate = probe @ u, probe @ v
        for key, x, y in zip(rows, (*tilt, tilt.sum()), (*rate, rate.sum()), strict=True):
            rows[key].append(dict(time_s=i*dt, tilt_nrad=x, tilt_rate_nrad_s=y))

    save(0)
    for i, (k, d, force) in enumerate(endpoints, 1):
        trial = u+dt*v+c*a
        speed = v+b*a
        if defects is not None:
            residual, du, dv = defects[i-1]
            trial[:, 3] += du
            speed[:, 4] += dv
        rhs = -k @ trial-d @ speed
        rhs[:, 1] += force
        if defects is not None:
            rhs[:, 2] += residual
        a = splu((mass+b*d+c*k).tocsc()).solve(rhs)
        u, v = trial+c*a, speed+b*a
        save(i)
    return dict(traces=rows, windows={k: exposure(r, *gate) for k, r in rows.items()},
                max_return_N=max(float(np.max(abs(force))) for _, _, force in endpoints))


def defects_at_step(mass, frame, previous, current, dt):
    """Evaluate the signed equations on stored states, without an effective matrix."""
    k, d, force = frame
    u, v, a = (np.asarray(x, np.longdouble) for x in current)
    x, y, z = (np.asarray(t, np.longdouble) for t in previous)
    half = np.longdouble(dt)/2
    return (mass @ a+d @ v+k @ u-force,
            (u-x)-dt*y-half**2*(z+a), (v-y)-half*(z+a))


def audit(mass, endpoints, first, second, probe, dt, gate, observed, uncorrected):
    """Factor out common loads before measuring defects of the signed difference."""
    if len(first) != len(second) or len(first) != len(endpoints)+1 or not endpoints:
        raise ValueError("two motions must cover the initial state and each endpoint")
    records, defects, rows = [], [], []
    for i, (left, right) in enumerate(zip(first, second, strict=True)):
        current = tuple(np.asarray(y, np.longdouble)-x for x, y in zip(left, right, strict=True))
        u, v, a = current
        rows.append(dict(time_s=i*dt, tilt_nrad=float(probe @ u), tilt_rate_nrad_s=float(probe @ v)))
        if i == 0:
            if v.any() or a.any():
                raise ValueError("equal initial velocities and accelerations required")
            change = np.asarray(u, float)
        else:
            step = defects_at_step(mass, endpoints[i-1], previous, current, dt)
            defects.append(tuple(np.asarray(t, float) for t in step))
            force, displacement, speed = (float(np.max(abs(t))) for t in step)
            records.append(dict(time_s=i*dt, balance_N=force, displacement_m=displacement,
                                velocity_m_s=speed))
        previous = current
    corrected = propagate(mass, endpoints, change, probe, dt, gate, defects=defects)
    means = {key: r["mean_nrad"] for key, r in corrected["windows"].items()}
    nodal = exposure(rows, *gate)["mean_nrad"]
    return dict(records=records, mantissa_bits=np.finfo(np.longdouble).nmant+1,
                means_nrad=means, nodal_nrad=nodal, replay_minus_nodal_nrad=observed-nodal,
                nodal_minus_corrected_nrad=nodal-means["combined"],
                nodal_minus_uncorrected_nrad=nodal-uncorrected)
