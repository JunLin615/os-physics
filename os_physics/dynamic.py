"""Linear planar vibration in coordinates relative to a translating base."""
import numpy as np
from scipy.linalg import eigh

from .frame import _assemble


def _samples(value, shape, name):
    a = np.asarray(value, dtype=float)
    if a.shape not in (shape, shape[1:]) or not np.isfinite(a).all():
        raise ValueError(f"{name} needs finite samples of shape {shape} or {shape[1:]}")
    return np.broadcast_to(a, shape)


def _integrate(t, p, k, c):
    """Average-acceleration Newmark on unit-mass modes, initially at rest."""
    q = np.zeros_like(p)
    v = np.zeros_like(p)
    a = np.zeros_like(p)
    a[0] = p[0]
    for i, h in enumerate(np.diff(t), 1):
        q0 = q[i-1] + h*v[i-1] + h*h/4*a[i-1]
        v0 = v[i-1] + h/2*a[i-1]
        a[i] = (p[i] - c*v0 - k*q0) / (1 + c*h/2 + k*h*h/4)
        q[i] = q0 + h*h/4*a[i]
        v[i] = v0 + h/2*a[i]
    return q, v, a


def solve(nodes_m, elements, fixed=(), loads=None, gravity_m_s2=(0, 0),
          frequency_Hz=None, time_s=None, load_scale=1, base_m_s2=(0, 0),
          mass_damping_per_s=0, stiffness_damping_s=0, anchors=None):
    """Solve either a harmonic sweep or a transient, retaining every free mode."""
    if (frequency_Hz is None) == (time_s is None):
        raise ValueError("provide exactly one of frequency_Hz and time_s")
    harmonic = time_s is None
    x = np.asarray(frequency_Hz if harmonic else time_s, dtype=float)
    if x.ndim != 1 or not x.size or not np.isfinite(x).all() or (x < 0).any():
        raise ValueError("need a nonempty vector of nonnegative frequencies or times")
    if not harmonic and (x.size < 2 or x[0] != 0 or (np.diff(x) <= 0).any()):
        raise ValueError("time_s needs increasing samples starting at zero")
    damping = np.asarray([mass_damping_per_s, stiffness_damping_s], dtype=float)
    if damping.shape != (2,) or not np.isfinite(damping).all() or (damping < 0).any():
        raise ValueError("Rayleigh damping coefficients must be finite and nonnegative")
    base = _samples(base_m_s2, (x.size, 2), "base_m_s2")
    scale = _samples(load_scale, (x.size,), "load_scale")

    K, M, F, free, _, resolved, springs = _assemble(
        nodes_m, elements, fixed, loads, gravity_m_s2, anchors)
    if not free.size:
        raise ValueError("allow at least one free DOF for vibration")
    grid = np.ix_(free, free)
    k, modes = eigh(K[grid], M[grid])
    if (k <= 0).any():
        raise ValueError("nonpositive eigenvalue, check supports and scaling")
    c = damping[0] + damping[1]*k
    # Apply base inertia before restricting to free DOFs. Consistent mass
    # couples the free rows to the support columns.
    rigid = np.tile(np.eye(3)[:, :2], (len(nodes_m), 1))
    force = scale[:, None]*F[free] - base @ (M[free] @ rigid).T
    p = force @ modes
    shapes = np.zeros((len(F), free.size))
    shapes[free] = modes

    def field(coeff):
        return (coeff @ shapes.T).reshape(x.size, len(nodes_m), 3)

    support = (base @ rigid.T).reshape(x.size, len(nodes_m), 3)
    def actions(u, v, acc):
        # Absolute inertia, relative deformation and damping. Fixed rows give
        # the restraint forces, free rows give the equilibrium residual.
        shape = (x.size, -1)
        elastic = u + damping[1]*v
        inertia = acc + damping[0]*v
        reaction = (inertia.reshape(shape) @ M.T + elastic.reshape(shape) @ K.T
                    - scale[:, None]*F)
        return reaction.reshape(u.shape), -springs.reshape(-1, 3)*elastic

    if harmonic:
        w = 2*np.pi*x[:, None]
        if ((c == 0) & np.isclose(k, w*w, rtol=1e-12, atol=0)).any():
            raise ValueError("undamped resonance, supply damping or change frequency")
        u = field(p / (k - w*w + 1j*w*c))
        acc = support - (w*w)[:, :, None]*u
        reaction, spring = actions(u, 1j*w[:, :, None]*u, acc)
        return dict(frequency_Hz=x.tolist(), anchors=resolved,
                    reaction_real_N_Nm=reaction.real.tolist(),
                    reaction_imag_N_Nm=reaction.imag.tolist(),
                    spring_real_N_Nm=spring.real.tolist(),
                    spring_imag_N_Nm=spring.imag.tolist(),
                    relative_real_m_rad=u.real.tolist(),
                    relative_imag_m_rad=u.imag.tolist(),
                    absolute_accel_real_m_rad_s2=acc.real.tolist(),
                    absolute_accel_imag_m_rad_s2=acc.imag.tolist())
    q, v, a = _integrate(x, p, k, c)
    u, velocity, acc = field(q), field(v), support + field(a)
    reaction, spring = actions(u, velocity, acc)
    return dict(time_s=x.tolist(), anchors=resolved, relative_m_rad=u.tolist(),
                reaction_N_Nm=reaction.tolist(), spring_N_Nm=spring.tolist(),
                relative_velocity_m_rad_s=velocity.tolist(),
                absolute_accel_m_rad_s2=acc.tolist())
