"""Independent prescribed harmonic support displacements in an inertial frame."""
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

from . import _sparse, shutter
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


def _anchors(groups, fixed, size, field):
    values = np.zeros(size)
    assigned = set()
    for group in groups:
        optional = {"weights"} if field == "stiffness_N_m" else set()
        if not isinstance(group, dict) or set(group) - optional != {"dofs", field}:
            raise ValueError(f"each group needs dofs and {field}")
        ids = _indices(group["dofs"], size, "dofs")
        if (not len(ids) or len(set(ids)) != len(ids) or assigned.intersection(ids)
                or not set(ids).issubset(fixed)):
            raise ValueError(f"{field} needs unique nonempty dofs from fixed")
        assigned.update(ids)
        value = float(_array(group[field], (), field))
        if field == "stiffness_N_m" and value <= 0:
            raise ValueError("spring stiffness_N_m must be positive")
        if "weights" in group:
            weights = _array(group["weights"], ids.shape, "weights")
            if min(weights) <= 0 or not np.isclose(sum(weights), 1, rtol=1e-12, atol=0):
                raise ValueError("spring weights must be positive and sum to one")
            values[ids] = value*weights
        else:
            values[ids] = value
    return values


def _bed(structure, fixed, stiffness, faces):
    """Integrate graded P1 actuator springs in the support DOF space."""
    if not faces:
        return diags(stiffness).tocsr()
    from collections import Counter
    from itertools import combinations
    exterior = Counter(tuple(sorted(f)) for cell in structure["tetrahedra"]
                       for f in combinations(cell, 3))
    xyz = np.asarray(structure["nodes_m"], float)
    assigned = set()
    indices, blocks = [], []
    for row in faces:
        face = _indices(row["nodes"], len(xyz), "nodes")
        axis = row["axis"]
        if type(axis) is not int or axis not in (0, 1, 2):
            raise ValueError("face spring axis must be 0, 1 or 2")
        key = tuple(sorted(face))
        if exterior[key] != 1 or (key, axis) in assigned:
            raise ValueError("use each exterior triangle once per axis")
        assigned.add((key, axis))
        ids = 3*face + axis
        if not set(ids).issubset(fixed) or stiffness[ids].any():
            raise ValueError("face spring needs fixed DOFs without nodal springs")
        k = _array(row["stiffness_N_m3"], (3,), "stiffness_N_m3")
        if min(k) < 0 or max(k) == 0:
            raise ValueError("nonnegative spring densities with positive total required")
        a, b, c = xyz[face]
        area = np.linalg.norm(np.cross(b-a, c-a))/2
        # Integral of N_i N_j N_l is area times 1/60, 1/30 or 1/10
        # for three distinct, two equal or three equal vertex indices.
        block = area*(1+np.eye(3))*(k.sum()+k[:, None]+k[None, :])/60
        indices.append(ids)
        blocks.append(block)
    return _sparse.matrix(indices, blocks, len(stiffness)) + diags(stiffness)


def _expose(frame, coordinates, hz, selected, windows_s, far_offset_s=0.):
    dx, dy, dz = coordinates[1] - coordinates[0]
    if dx <= 0 or dy != 0 or dz != 0:
        raise ValueError("exposure requires near then far nodes aligned along +x")
    windows = np.asarray(windows_s, float)
    if windows.ndim != 2 or windows.shape[1] != 4:
        raise ValueError("windows_s needs rows of four shutter times")
    offset = float(_array(far_offset_s, (), "far_offset_s"))
    shifted = windows + [0., 0., offset, offset]
    near, far = [dict(tones=[[hz, value.real, value.imag]]) for value in selected[:, 2]]
    return shutter.solve(frame=frame, source="support_drive", baseline_m=dx,
                         near=near, far=far, windows_s=shifted)["exposures"]


def solve(structure, drive_Hz, prescribed_real_m, prescribed_imag_m, observe,
          stiffness_s=0, audit_modes=None, springs=(), delays=(), exposure=None, face_springs=()):
    """Sparse direct response with internal stiffness-proportional damping."""
    free, K, M, mass = _full_system(**structure)
    fixed = _indices(structure["fixed"], K.shape[0], "fixed")
    ids = _indices(observe, K.shape[0]//3, "observe")
    for name, group in (("fixed", fixed), ("observe", ids)):
        if not len(group) or len(np.unique(group)) != len(group):
            raise ValueError(f"{name} requires nonempty unique indices")
    if exposure is not None:
        if len(ids) != 2:
            raise ValueError("exposure requires two observe nodes")
        probes = np.asarray(structure["nodes_m"], float)[ids]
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
    stiffness = _anchors(springs, fixed, K.shape[0], "stiffness_N_m")
    delay = _anchors(delays, fixed, K.shape[0], "delay_s")[fixed]
    prescribed *= np.exp(-2j*np.pi*frequencies[:, None]*delay)
    bed = _bed(structure, fixed, stiffness, face_springs)
    elastic = bed.diagonal()[fixed] > 0
    if elastic.any():
        free = np.union1d(free, fixed[elastic])
    grid = np.ix_(free, free)
    k, m = K[grid], M[grid]
    if elastic.any():
        spring_k = bed[grid]
        actuator = bed[np.ix_(fixed, fixed)]
        k = k + spring_k
    static = _sparse.factor(k, "check fixed DOFs, rigid motion and mesh conditioning")
    if audit_modes is not None:
        w2, phi = _modes(k, m, audit_modes)
        natural = np.sqrt(w2)/(2*np.pi)
        if elastic.any():
            # The undamped modes diagonalize K + spring_k, not the solid loss.
            damping = b*(phi.T @ (K[grid] @ phi))
    else:
        del static
    samples = []
    for hz, motion in zip(frequencies, prescribed):
        w = 2*np.pi*hz
        D = (1 + 1j*w*b)*K - w*w*M
        u = np.zeros(K.shape[0], complex)
        u[fixed[~elastic]] = motion[~elastic]
        load = -(D @ u)[free]
        operator = D[grid]
        if elastic.any():
            # Undamped springs act on support-to-solid relative motion.
            applied = np.zeros_like(u)
            applied[fixed] = actuator @ motion
            load += applied[free]
            operator = operator + spring_k
        if audit_modes is not None:
            # Lift by the static displacement so slow support motion survives truncation.
            f0 = -(K @ u)[free]
            if elastic.any():
                f0 += applied[free]
            lift = static(f0.real) + 1j*static(f0.imag)
            lifted = u.copy()
            lifted[free] = lift
        u[free] = _harmonic_solution(operator, k, m, w, hz, load)
        force = D @ u
        reaction = force[fixed]
        if elastic.any():
            force[fixed] -= actuator @ (motion - u[fixed])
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
        if exposure is not None:
            samples[-1]["exposures"] = _expose(structure["frame"], probes, hz, selected, **exposure)
        if audit_modes is not None:
            inertia = w*w*(M @ lifted)[free]
            if elastic.any():
                reduced = np.diag(w2-w*w) + 1j*w*damping
                rhs = phi.T @ (inertia - 1j*w*b*(K @ lifted)[free])
                try:
                    q = np.linalg.solve(reduced, rhs)
                except np.linalg.LinAlgError as exc:
                    raise ValueError(f"singular modal response at {hz} Hz, check resonance") from exc
            else:
                q = (phi.T @ inertia)/((1+1j*w*b)*w2-w*w)
            error = np.zeros_like(u)
            error[free] = u[free] - lift - phi @ q
            samples[-1]["audit"] = dict(
                natural_Hz=natural.tolist(), drive_minus_natural_Hz=(hz-natural).tolist(),
                max_error_m=float(np.max(abs(error))),
                observed_error_m=abs(error.reshape(-1, 3)[ids]).tolist())
            audit = samples[-1]["audit"]
            if elastic.any():
                audit["modal_damping_per_s"] = damping.tolist()
            else:
                audit["damping_ratio"] = (b*np.sqrt(w2)/2).tolist()
            if exposure is not None:
                modal = (u-error).reshape(-1, 3)[ids]
                windows = _expose(structure["frame"], probes, hz, modal, **exposure)
                audit["modal_minus_direct_rad"] = [
                    row["reading_rad"] - direct["reading_rad"]
                    for row, direct in zip(windows, samples[-1]["exposures"])]
    return dict(frame=structure["frame"], mass_kg=mass, fixed=fixed.tolist(),
                observe=ids.tolist(), stiffness_s=b, samples=samples)
