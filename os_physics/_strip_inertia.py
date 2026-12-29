"""All-mode response to piecewise linear thermal equilibrium motion."""
import numpy as np
from scipy.linalg import eigh, expm

from .frame import _assemble


def motion(times, model, equilibrium, reactions, *, source, mass_per_s, stiffness_s):
    if not isinstance(source,str) or not source.strip():
        raise ValueError("describe the strip damping source")
    damping = np.asarray([mass_per_s, stiffness_s],float)
    if damping.shape != (2,) or np.any(damping < 0) or not np.isfinite(damping).all():
        raise ValueError("finite nonnegative Rayleigh coefficients required")
    elements = [dict(item) for item in model["elements"]]
    for item in elements:
        item.pop("fibre_y_m",None)
    full_k,full_m,_,free,_,anchors,springs = _assemble(
        model["nodes_m"],elements,(),None,(0.,0.),model["anchors"])
    if not len(free):
        raise ValueError("allow at least one free DOF for strip inertia")
    grid = np.ix_(free,free)
    k,m = full_k[grid],full_m[grid]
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
    delta = offset@shapes.T
    velocity = speed@shapes.T
    acceleration = (-w2*offset-c*speed)@shapes.T
    correction = delta[:,-3:]
    tip = static[:,-3:]+correction
    # Add only dynamic corrections to the known static residual. Include
    # fixed/free mass coupling and the damping of ground springs.
    fixed = np.asarray(reactions).reshape(static.shape)+(delta+stiffness_s*velocity)@full_k.T
    fixed += (acceleration+mass_per_s*velocity)@full_m.T
    at_spring = -springs*(static+delta+stiffness_s*velocity)
    supports = []
    for node in sorted({entry["node"] for entry in anchors.values()}):
        block = slice(3*node,3*node+3)
        supports.append(dict(node=node, reaction_N_Nm=fixed[:,block].tolist(),
                             spring_N_Nm=at_spring[:,block].tolist()))
    return dict(source=source, supports=supports,
                energy=_energy(times, target, offset, speed, w2, c), mass_per_s=mass_per_s, stiffness_s=stiffness_s,
                frequencies_Hz=(omega/(2*np.pi)).tolist(), tip_m_rad=tip.tolist(),
                velocity_m_rad_s=(speed@shapes[-3:].T).tolist(),
                minus_static_m_rad=correction.tolist(),
                peak_abs_rotation_index=int(np.argmax(abs(tip[:,2]))))

def _energy(times, target, offset, speed, k, c):
    """Equivalent-force work on the elastic mechanical model."""
    q = target+offset
    elastic = .5*(q*q)@k
    kinetic = .5*np.sum(speed**2,axis=1)
    error_energy = kinetic+.5*(offset**2)@k
    dt = np.diff(times)[:,None]
    slope = np.diff(target,axis=0)/dt
    impulse = np.diff(speed,axis=0)+c*np.diff(q,axis=0)
    # Integrate p dq by parts, p=k*s. Integral(q) follows from the ODE.
    integral = .5*dt*(target[1:]+target[:-1])-impulse/k
    work = np.diff((target*q)@k)-np.sum(slope*k*integral,axis=1)
    # Integrate the derivative of (v^2 + k*(q-s)^2)/2.
    loss = np.sum(slope*impulse,axis=1)-np.diff(error_energy)
    if not np.any(c):
        loss[:] = 0.
    residual = work-loss-np.diff(kinetic)-np.diff(elastic)
    return dict(elastic_J=elastic.tolist(), kinetic_J=kinetic.tolist(), work_J=work.tolist(),
                damping_J=loss.tolist(), imbalance_J=residual.tolist())
