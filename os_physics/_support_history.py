"""Average-acceleration integration in the inertial frame with moving supports."""
import numpy as np

from . import _sparse
from .frame import _array


def integrate(K, M, b, bed, free, fixed, ids, *, times_s, support_m_s2,
              initial_m=None, initial_m_s=None, anchor_m=None, anchor_m_s=None):
    t = np.asarray(times_s, float)
    if (t.ndim != 1 or len(t) < 2 or t[0] != 0 or not np.isfinite(t).all()
            or np.any(np.diff(t) <= 0)):
        raise ValueError("times_s must start at zero and increase strictly")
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
    return dict(times_s=t.tolist(), integrator="newmark_average_acceleration", **out)
