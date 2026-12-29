"""Average-acceleration integration in the inertial frame with moving supports."""
import numpy as np

from . import _sparse
from .frame import _array


def integrate(K, M, b, bed, free, fixed, ids, *, times_s, support_m_s2=None, acceleration_logs=None,
              initial_m=None, initial_m_s=None, anchor_m=None, anchor_m_s=None):
    t = np.asarray(times_s, float)
    if (t.ndim != 1 or len(t) < 2 or t[0] != 0 or not np.isfinite(t).all()
            or np.any(np.diff(t) <= 0)):
        raise ValueError("times_s must start at zero and increase strictly")
    extra = {}
    if acceleration_logs is not None:
        from .sensor_log import acceleration_drive
        if support_m_s2 is not None:
            raise ValueError("choose acceleration_logs or support_m_s2")
        info = acceleration_drive(t, acceleration_logs, len(fixed))
        t = np.asarray(info.pop("times_s"))
        support_m_s2 = info.pop("support_m_s2")
        extra["acquisition"] = info
    drive = _array(support_m_s2, (len(t), len(fixed)), "support_m_s2")
    rigid = bed.diagonal()[fixed] == 0
    locked = fixed[rigid]

    def initial(field, anchor, unit):
        shape = (K.shape[0]//3, 3)
        x = np.zeros(K.shape[0]) if field is None else _array(field, shape, "initial_"+unit).flatten()
        y = x[fixed] if anchor is None else _array(anchor, fixed.shape, "anchor_"+unit)
        if not np.array_equal(x[locked], y[rigid]):
            raise ValueError("rigid supports require matching initial and anchor states")
        return x, y

    u, q = initial(initial_m, anchor_m, "m")
    v, r = initial(initial_m_s, anchor_m_s, "m_s")
    a = np.zeros_like(u)
    S = bed[np.ix_(fixed, fixed)]
    C = b*K
    grid = np.ix_(free, free)
    m, c, k = M[grid], C[grid], (K+bed)[grid]
    out = {name: [] for name in ("displacement_m", "velocity_m_s", "acceleration_m_s2",
                                  "anchor_m", "anchor_m_s", "reaction_N", "kinetic_J",
                                  "strain_J", "spring_J", "work_J", "dissipated_J",
                                  "imbalance_J", "max_residual_N")}
    work = heat = 0.
    last = None
    for i, prescribed in enumerate(drive):
        if i:
            dt = t[i]-t[i-1]
            if dt != last:
                step = _sparse.factor(m+.5*dt*c+.25*dt**2*k, "check dynamic conditioning")
                last = dt
            previous_v, previous_q, previous_force = v, q, reaction
            new_r = r+.5*dt*(drive[i-1]+prescribed)
            q = q+.5*dt*(r+new_r)
            r = new_r
            u = u+dt*v+.25*dt**2*a
            v = v+.5*dt*a
            u[locked], v[locked] = q[rigid], r[rigid]
        else:
            step = _sparse.factor(m, "check mass conditioning")
        # Include known acceleration in the consistent mass term, even at t=0.
        a[free] = 0.
        a[locked] = prescribed[rigid]
        rhs = -(K @ u + C @ v + M @ a)
        rhs[fixed] += S @ (q-u[fixed])
        a[free] = step(rhs[free])
        if i:
            u[free] += .25*dt**2*a[free]
            v[free] += .5*dt*a[free]
        force = M @ a + C @ v + K @ u
        gap = q-u[fixed]
        spring_force = S @ gap
        reaction = np.where(rigid, force[fixed], spring_force)
        force[fixed] -= spring_force
        kinetic = .5*v @ (M @ v)
        strain = .5*u @ (K @ u)
        spring = .5*gap @ spring_force
        if i:
            mean = .5*(v+previous_v)
            heat += dt*mean @ (C @ mean)
            work += .5*(q-previous_q) @ (reaction+previous_force)
        else:
            initial_energy = kinetic+strain+spring
        for key, field in (("displacement_m", u), ("velocity_m_s", v), ("acceleration_m_s2", a)):
            out[key].append(field.reshape(-1, 3)[ids].tolist())
        out["anchor_m"].append(q.tolist())
        out["anchor_m_s"].append(r.tolist())
        out["reaction_N"].append(reaction.tolist())
        out["kinetic_J"].append(float(kinetic))
        out["strain_J"].append(float(strain))
        out["spring_J"].append(float(spring))
        out["work_J"].append(float(work))
        out["dissipated_J"].append(float(heat))
        out["imbalance_J"].append(float(initial_energy+work-heat-kinetic-strain-spring))
        out["max_residual_N"].append(float(np.max(abs(force[free]))))
    return dict(times_s=t.tolist(), integrator="newmark_average_acceleration", **extra, **out)


def expose(history, structure, ids, probes, exposure):
    """Apply two shutters to a transient displacement trace and its datum motion."""
    from . import shutter
    from ._support_random import _footprints, _rigid
    if (not isinstance(exposure, dict)
            or set(exposure)-{"far_offset_s", "footprints", "datum_nodes"} != {"windows_s"}):
        raise ValueError("use windows_s and optional far_offset_s, footprints, datum_nodes")
    times = np.array(history["times_s"])
    u = np.asarray(history["displacement_m"])
    z = u[:, :, 2]
    if "footprints" in exposure:
        a, probes, delta = _footprints(probes, exposure["footprints"])
        z = z @ a.T
        history["footprints"] = dict(centroids_m=probes.tolist(), mean_z_m=z.tolist())
    else:
        if len(ids) != 2:
            raise ValueError("exposure requires two observe nodes or footprints")
        delta = probes[1] - probes[0]
    dx, dy, dz = delta
    if dx <= 0 or max(abs(dy), abs(dz)) > 1e-12*dx:
        raise ValueError("exposure requires near then far centroids aligned along +x")
    windows = np.asarray(exposure["windows_s"], float)
    if windows.ndim != 2 or windows.shape[1] != 4:
        raise ValueError("use four columns in windows_s")
    offset = float(_array(exposure.get("far_offset_s", 0.), (), "far_offset_s"))

    def sample(values):
        return shutter.solve(
            frame=structure["frame"], source="support_drive", baseline_m=dx,
            windows_s=windows+[0, 0, offset, offset],
            near=dict(times_s=times, z_m=values[:, 0]),
            far=dict(times_s=times, z_m=values[:, 1]))["exposures"]

    history["exposures"] = sample(z)
    if "datum_nodes" in exposure:
        # A single real trace per time, duration-normalized trapezoid for squared misfit.
        weights = shutter._weights(times)/times[-1]
        rigid, history["datum"] = _rigid(
            u[..., None], np.asarray(structure["nodes_m"], float), ids, exposure["datum_nodes"],
            probes, np.ones((len(times), 1, 1)), weights)
        values = rigid[:, :, 0]
        history["datum"]["rigid_z_m"] = values.tolist()
        for row, fit, residual in zip(history["exposures"], sample(values), sample(z-values)):
            row["rigid_difference_m"] = fit["difference_m"]
            row["residual_difference_m"] = residual["difference_m"]
