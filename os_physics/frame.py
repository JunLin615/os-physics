"""Small-strain planar Euler–Bernoulli frames with rigid joints, SI units."""
import numpy as np
from scipy.linalg import block_diag, eigh


def _array(values, shape, name):
    a = np.asarray(values, dtype=float)
    if a.shape != shape or not np.isfinite(a).all():
        raise ValueError(f"{name} needs finite values of shape {shape}")
    return a


def _indices(values, size, name):
    ids = np.asarray(values)
    if ids.ndim != 1 or (ids.size and (ids.dtype.kind not in "iu"
                                      or ids.min() < 0 or ids.max() >= size)):
        raise ValueError(f"{name} needs integer indices in [0, {size})")
    return ids.astype(int)


def _member(xy, gravity, E_Pa, area_m2, I_m4, rho_kg_m3, alpha_per_K=0,
            delta_K=0, gradient_K_m=0):
    E, A, I, rho, alpha, delta, gradient = _array(
        [E_Pa, area_m2, I_m4, rho_kg_m3, alpha_per_K, delta_K, gradient_K_m],
        (7,), "member properties")
    if min(E, A, I, rho) <= 0:
        raise ValueError("E_Pa, area_m2, I_m4 and rho_kg_m3 must be positive")
    dx = xy[1] - xy[0]
    L = np.linalg.norm(dx)
    if L == 0:
        raise ValueError("coincident member ends")
    c, s = dx / L
    rotation = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    transform = block_diag(rotation, rotation)
    axial = np.ix_([0, 3], [0, 3])
    bending = np.ix_([1, 2, 4, 5], [1, 2, 4, 5])
    k = np.zeros((6, 6))
    m = np.zeros_like(k)
    k[axial] = E*A/L * np.array([[1, -1], [-1, 1]])
    k[bending] = E*I/L**3 * np.array([
        [12, 6*L, -12, 6*L],
        [6*L, 4*L**2, -6*L, 2*L**2],
        [-12, -6*L, 12, -6*L],
        [6*L, 2*L**2, -6*L, 4*L**2]])
    m[axial] = rho*A*L/6 * np.array([[2, 1], [1, 2]])
    m[bending] = rho*A*L/420 * np.array([
        [156, 22*L, 54, -13*L],
        [22*L, 4*L**2, 13*L, -3*L**2],
        [54, 13*L, 156, -22*L],
        [-13*L, -3*L**2, -22*L, 4*L**2]])
    # Positive local y temperature gradient lengthens the upper fibres.
    N, B = E*A*alpha*delta, -E*I*alpha*gradient
    f = m @ np.tile(rotation @ np.r_[gravity, 0.], 2)
    f += [-N, 0, -B, N, 0, B]
    return transform, k, m, f, A


def assemble(nodes_m, elements, fixed, loads=None, gravity_m_s2=(0, 0)):
    """Return full K, M, force, free DOF indices and member recovery records."""
    n = len(nodes_m)
    xy = _array(nodes_m, (n, 2), "nodes_m")
    gravity = _array(gravity_m_s2, (2,), "gravity_m_s2")
    size = 3*n
    free = np.setdiff1d(np.arange(size), _indices(fixed, size, "fixed"))
    K = np.zeros((size, size))
    M = np.zeros_like(K)
    F = np.zeros(size) if loads is None else _array(loads, (n, 3), "loads").flatten()
    records = []
    for element in elements:
        spec = dict(element)
        ids = _indices(spec.pop("nodes", []), n, "element nodes")
        if len(ids) != 2:
            raise ValueError("each member needs two nodes")
        dofs = (3*ids[:, None] + np.arange(3)).ravel()
        T, k, m, f, area = _member(xy[ids], gravity, **spec)
        grid = np.ix_(dofs, dofs)
        K[grid] += T.T @ k @ T
        M[grid] += T.T @ m @ T
        F[dofs] += T.T @ f
        records.append((dofs, T, k, f, area))
    if not records or np.any(M.diagonal() <= 0):
        raise ValueError("connect every node to at least one member")
    if free.size:
        reduced = K[np.ix_(free, free)]
        scale = np.sqrt(reduced.diagonal())
        if np.linalg.matrix_rank(reduced / scale[:, None] / scale) < free.size:
            raise ValueError("check fixed DOFs, connectivity or ill-conditioned frame")
    return K, M, F, free, records


def solve(nodes_m, elements, fixed, loads=None, gravity_m_s2=(0, 0), modes=0):
    """Solve static equilibrium and optionally undamped unstressed modes."""
    K, M, F, free, records = assemble(nodes_m, elements, fixed, loads, gravity_m_s2)
    if type(modes) is not int or not 0 <= modes <= free.size:
        raise ValueError(f"modes must be an integer from 0 to {free.size}")
    grid = np.ix_(free, free)
    u = np.zeros_like(F)
    u[free] = np.linalg.solve(K[grid], F[free])
    reaction = K @ u - F
    shapes = np.zeros((modes, len(F)))
    frequency = []
    if modes:
        w2, v = eigh(K[grid], M[grid], subset_by_index=(0, modes-1))
        if np.any(w2 <= 0):
            raise ValueError("nonpositive eigenvalue, check supports and scaling")
        frequency = (np.sqrt(w2) / (2*np.pi)).tolist()
        shapes[:, free] = v.T
    ends, stress = [], []
    for dofs, T, k, f, area in records:
        forces = k @ (T @ u[dofs]) - f
        ends.append(forces.tolist())
        stress.append(float((forces[3] - forces[0]) / (2*area)))
    return dict(displacement_m_rad=u.reshape(-1, 3).tolist(),
                reaction_N_Nm=reaction.reshape(-1, 3).tolist(),
                axial_stress_Pa=stress, local_end_N_Nm=ends,
                frequency_Hz=frequency,
                mode_shapes=shapes.reshape(modes, len(nodes_m), 3).tolist())
