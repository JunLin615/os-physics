"""All-mode response to piecewise linear thermal equilibrium motion."""
import numpy as np
from scipy.linalg import eigh, expm

from .frame import assemble


def motion(times, model, equilibrium, *, source, mass_per_s, stiffness_s):
    if not isinstance(source,str) or not source.strip():
        raise ValueError("describe the strip damping source")
    damping = np.asarray([mass_per_s, stiffness_s],float)
    if damping.shape != (2,) or np.any(damping < 0) or not np.isfinite(damping).all():
        raise ValueError("finite nonnegative Rayleigh coefficients required")
    elements = [dict(item) for item in model["elements"]]
    for item in elements:
        item.pop("fibre_y_m",None)
    k,m,_,free,_ = assemble(model["nodes_m"],elements,anchors=model["anchors"])
    if not len(free):
        raise ValueError("allow at least one free DOF for strip inertia")
    grid = np.ix_(free,free)
    k,m = k[grid],m[grid]
    w2,modes = eigh(k,m)
    if np.any(w2<=0):
        raise ValueError("strip modes unresolved, check supports")
    omega = np.sqrt(w2)
    c = mass_per_s+stiffness_s*w2
    # For e = q - q_static and v = q', advance [omega e, v, q_static'].
    # Each interval has constant q_static'. Start in equilibrium at rest.
    op = np.zeros((len(free),3,3))
    op[:,0,1],op[:,0,2] = omega,-omega
    op[:,1,0],op[:,1,1] = -omega,-c
    static = np.asarray(equilibrium).reshape(len(times),-1)
    target = static[:,free] @ (m@modes)
    state = np.zeros((len(free),3))
    offset = np.zeros_like(target)
    speed = np.zeros_like(target)
    last = None
    for i,dt in enumerate(np.diff(times),1):
        if dt != last:
            step = expm(dt*op)
            last = dt
        state[:,2] = (target[i]-target[i-1])/dt
        state = np.einsum("ijk,ik->ij",step,state)
        offset[i] = state[:,0]/omega
        speed[i] = state[:,1]
    shapes = np.zeros((static.shape[1],len(free)))
    shapes[free] = modes
    correction = offset@shapes[-3:].T
    tip = static[:,-3:]+correction
    return dict(source=source, mass_per_s=mass_per_s, stiffness_s=stiffness_s,
                frequencies_Hz=(omega/(2*np.pi)).tolist(), tip_m_rad=tip.tolist(),
                velocity_m_rad_s=(speed@shapes[-3:].T).tolist(),
                minus_static_m_rad=correction.tolist(),
                peak_abs_rotation_index=int(np.argmax(abs(tip[:,2]))))
