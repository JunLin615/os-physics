"""Independent prescribed harmonic support displacements in an inertial frame."""
import numpy as np

from . import _sparse
from .base_response import _harmonic_solution
from .frame import _array, _indices
from .solid_modes import _full_system


def solve(structure, drive_Hz, prescribed_real_m, prescribed_imag_m, observe,
          stiffness_s=0):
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
    _sparse.factor(k, "check fixed DOFs, rigid motion and mesh conditioning")
    samples = []
    for hz, motion in zip(frequencies, prescribed):
        w = 2*np.pi*hz
        D = (1 + 1j*w*b)*K - w*w*M
        u = np.zeros(K.shape[0], complex)
        u[fixed] = motion
        u[free] = _harmonic_solution(D[grid], k, m, w, hz, -(D @ u)[free])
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
    return dict(frame=structure["frame"], mass_kg=mass, fixed=fixed.tolist(),
                observe=ids.tolist(), stiffness_s=b, samples=samples)
