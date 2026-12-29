"""Independent prescribed harmonic support displacements in an inertial frame."""
import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh

from . import _sparse
from .base_response import _harmonic_solution
from .frame import _array, _indices
from .solid_modes import _full_system


def _modes(k, m, count):
    size = k.shape[0]
    if type(count) is not int or not 1 <= count <= size:
        raise ValueError("audit_modes needs a positive integer up to the free DOF count")
    if count + 1 >= size:
        values, vectors = eigh(k.toarray(), m.toarray())
    else:
        # A constant start can miss antisymmetric motion. Keep replay independent
        # of global random state without selecting a symmetry class.
        start = np.random.default_rng(0).standard_normal(size)
        values, vectors = eigsh(k, k=count+1, M=m, sigma=0., which="LM", v0=start)
    if values[0] <= 0:
        raise ValueError("nonpositive audit frequency, check supports")
    if count < size and np.isclose(values[count-1], values[count], rtol=1e-9, atol=0):
        raise ValueError("audit_modes splits a repeated mode, include the full cluster")
    return values[:count], vectors[:, :count]


def solve(structure, drive_Hz, prescribed_real_m, prescribed_imag_m, observe,
          stiffness_s=0, audit_modes=None):
    """Sparse direct response with internal stiffness-proportional damping."""
    free, K, M, mass = _full_system(**structure)
    fixed = _indices(structure["fixed"], K.shape[0], "fixed")
    ids = _indices(observe, K.shape[0]//3, "observe")
    for name, group in (("fixed", fixed), ("observe", ids)):
        if not len(group) or len(np.unique(group)) != len(group):
            raise ValueError(f"{name} requires nonempty unique indices")
    frequencies = np.asarray(drive_Hz, float)
    if (frequencies.ndim != 1 or not frequencies.size or (frequencies < 0).any()
            or not np.isfinite(frequencies).all()):
        raise ValueError("drive_Hz needs finite nonnegative frequencies")
    b = float(_array(stiffness_s, (), "stiffness_s"))
    if b < 0:
        raise ValueError("stiffness_s must be nonnegative")
    shape = (len(frequencies), len(fixed))
    prescribed = (_array(prescribed_real_m, shape, "prescribed_real_m")
                  + 1j*_array(prescribed_imag_m, shape, "prescribed_imag_m"))
    grid = np.ix_(free, free)
    k, m = K[grid], M[grid]
    static = _sparse.factor(k, "check fixed DOFs, rigid motion and mesh conditioning")
    if audit_modes is not None:
        w2, phi = _modes(k, m, audit_modes)
        natural = np.sqrt(w2)/(2*np.pi)
    else:
        del static
    samples = []
    for hz, motion in zip(frequencies, prescribed):
        w = 2*np.pi*hz
        D = (1 + 1j*w*b)*K - w*w*M
        u = np.zeros(K.shape[0], complex)
        u[fixed] = motion
        load = -(D @ u)[free]
        if audit_modes is not None:
            # Lift by the static displacement so slow support motion survives truncation.
            f0 = -(K @ u)[free]
            lift = static(f0.real) + 1j*static(f0.imag)
            lifted = u.copy()
            lifted[free] = lift
        u[free] = _harmonic_solution(D[grid], k, m, w, hz, load)
        force = D @ u
        reaction = force[fixed]
        selected = u.reshape(-1, 3)[ids]
        power = 0.5*(reaction.conj() * (1j*w*motion)).real
        loss = 0.5*b*w*w*np.vdot(u, K @ u).real
        samples.append(dict(
            frequency_Hz=float(hz), displacement_real_m=selected.real.tolist(),
            displacement_imag_m=selected.imag.tolist(),
            reaction_real_N=reaction.real.tolist(), reaction_imag_N=reaction.imag.tolist(),
            support_power_W=power.tolist(), input_W=float(power.sum()),
            damping_W=float(loss), imbalance_W=float(power.sum()-loss),
            max_residual_N=float(np.max(abs(force[free])))))
        if audit_modes is not None:
            q = (phi.T @ (w*w*(M @ lifted)[free]))/((1+1j*w*b)*w2-w*w)
            error = np.zeros_like(u)
            error[free] = u[free] - lift - phi @ q
            samples[-1]["audit"] = dict(
                natural_Hz=natural.tolist(), drive_minus_natural_Hz=(hz-natural).tolist(),
                damping_ratio=(b*np.sqrt(w2)/2).tolist(),
                max_error_m=float(np.max(abs(error))),
                observed_error_m=abs(error.reshape(-1, 3)[ids]).tolist())
    return dict(frame=structure["frame"], mass_kg=mass, fixed=fixed.tolist(),
                observe=ids.tolist(), stiffness_s=b, samples=samples)
