"""All-mode response to piecewise linear thermal equilibrium motion."""
import numpy as np
from scipy.linalg import eigh, expm

from .frame import _assemble


def _added_mass(model, line_mass):
    """Integrate the transverse Hermite interpolant including constrained rows."""
    x = np.asarray(model["nodes_m"])[:,0]
    rates = np.asarray(line_mass, float)
    if rates.ndim == 0:
        rates = np.full(len(x)-1, float(rates))
    if rates.shape != (len(x)-1,) or np.any(rates < 0) or not np.isfinite(rates).all():
        raise ValueError("transverse_kg_m must be nonnegative, uniform or one value per cell")
    mass = np.zeros((3*len(x),3*len(x)))
    u,w = np.polynomial.legendre.leggauss(4)
    u = (u+1)/2
    for i,h in enumerate(np.diff(x)):
        shape = np.array([1-3*u**2+2*u**3,h*u*(1-u)**2,3*u**2-2*u**3,h*u**2*(u-1)])
        ids = 3*i+np.array([1,2,4,5])
        mass[np.ix_(ids,ids)] += rates[i]*h/2*((shape*w)@shape.T)
    return mass, float(rates@np.diff(x))


def motion(times, model, equilibrium, reactions, sections=None, *, source, mass_per_s, stiffness_s,
           transverse_kg_m=None):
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
    if transverse_kg_m is not None:
        added, total = _added_mass(model, transverse_kg_m)
        full_m += added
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
    report = dict(source=source, supports=supports,
                energy=_energy(times, target, offset, speed, w2, c), mass_per_s=mass_per_s, stiffness_s=stiffness_s,
                frequencies_Hz=(omega/(2*np.pi)).tolist(), tip_m_rad=tip.tolist(),
                velocity_m_rad_s=(speed@shapes[-3:].T).tolist(),
                minus_static_m_rad=correction.tolist(),
                peak_abs_rotation_index=int(np.argmax(abs(tip[:,2]))))

    if transverse_kg_m is not None:
        energy = .5*np.sum((velocity@added)*velocity,axis=1)
        report["added_mass"] = dict(total_kg=total, kinetic_J=energy.tolist())
    if sections is not None:
        report["fibres"] = _fibres(times, model, delta, *sections)
    return report


def _fibres(times, model, delta, y, static_stress):
    """Add mechanical strain increments to already corrected static stress."""
    x = np.array(model["nodes_m"])[:,0]
    h = np.diff(x)[None,:]
    modulus = np.array([element["E_Pa"] for element in model["elements"]])
    u = np.asarray(delta).reshape(len(times),len(x),3)
    axial = np.diff(u[:,:,0],axis=1)/h
    chord = np.diff(u[:,:,1],axis=1)/h
    left = u[:,:-1,2]
    right = u[:,1:,2]
    curvature = np.stack(((6*chord-4*left-2*right)/h,
                          (-6*chord+2*left+4*right)/h),axis=2)
    strain = axial[:,:,None,None]-curvature[:,:,:,None]*np.asarray(y)
    stress = np.asarray(static_stress)+modulus[None,:,None,None]*strain
    line = model.get("metadata",{}).get("transverse_load_N_m",0.)
    if line:
        # A uniform dead load adds a quadratic term to the linear endpoint
        # interpolation. Its stationary point can move with the dynamic field.
        moment = np.array([element["I_m4"] for element in model["elements"]])
        b = (line*h**2/(2*moment))[:,:,None]*np.asarray(y)
        change = stress[:,:,1]-stress[:,:,0]
        fraction = .5+np.divide(change,2*b,out=np.zeros_like(change),where=b!=0)
        fraction = np.clip(fraction,0,1)
        vertex = stress[:,:,0]+fraction*(change+b*(1-fraction))
        stress = np.concatenate((stress,vertex[:,:,None,:]),axis=2)

    def peak(index):
        t,cell,end,fibre = map(int,np.unravel_index(index,stress.shape))
        distance = x[cell+end] if end < 2 else x[cell]+h[0,cell]*fraction[t,cell,fibre]
        return dict(sample=t,time_s=float(times[t]),cell=cell,end=end if end < 2 else None,
                    x_m=float(distance),y_m=float(y[fibre]),normal_Pa=float(stress.flat[index]))
    return dict(minimum=peak(np.argmin(stress)), maximum=peak(np.argmax(stress)),
                min_normal_Pa=stress.min(axis=(1,2,3)).tolist(),
                max_normal_Pa=stress.max(axis=(1,2,3)).tolist())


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
