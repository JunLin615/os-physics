"""Consistent-mass small-vibration modes of linear tetrahedral solids."""
import numpy as np
from scipy.linalg import eigh

from . import _sparse
from .frame import _array, _indices
from .solid import _element


def _assemble(x, cells, materials, material_ids):
    n = len(x)
    cells = np.asarray(cells)
    if (cells.ndim != 2 or cells.shape[1] != 4 or not cells.size
            or cells.dtype.kind not in "iu" or cells.min() < 0 or cells.max() >= n
            or len(np.unique(np.sort(cells, axis=1), axis=0)) != len(cells)):
        raise ValueError("provide unique linear tetrahedra with four valid node indices")
    ids = _indices(material_ids, len(materials), "material_ids")
    if len(ids) != len(cells):
        raise ValueError("provide one material index per tetrahedron")
    indices, stiffness, inertia = [], [], []
    # Integral of N_i N_j is V (1 + delta_ij) / 20 for a linear tetrahedron.
    pattern = np.kron(np.ones((4, 4)) + np.eye(4), np.eye(3)) / 20
    total = 0.
    for nodes, mat in zip(cells.astype(int), ids):
        V, B, D, _, rho = _element(x[nodes], **materials[mat])
        if not np.isfinite(rho) or rho <= 0:
            raise ValueError("each material needs positive rho_kg_m3")
        dofs = (3*nodes[:, None] + np.arange(3)).ravel()
        total += rho * V
        indices.append(dofs)
        stiffness.append(V * B.T @ D @ B)
        inertia.append(rho * V * pattern)
    K = _sparse.matrix(indices, stiffness, 3*n)
    M = _sparse.matrix(indices, inertia, 3*n)
    if np.any(M.diagonal() <= 0):
        raise ValueError("connect every node to at least one tetrahedron")
    return K, M, float(total)


def _harmonic(w2, phi, participation, drive_Hz, base_m_s2, damping_ratio):
    frequencies = np.asarray(drive_Hz, float)
    if (frequencies.ndim != 1 or not frequencies.size or (frequencies < 0).any()
            or not np.isfinite(frequencies).all()):
        raise ValueError("drive_Hz needs nonnegative frequencies")
    base = _array(base_m_s2, (3,), "base_m_s2")
    zeta = _array(damping_ratio, (), "damping_ratio")
    if zeta < 0:
        raise ValueError("damping_ratio must be nonnegative")
    w = (2*np.pi*frequencies)[:, None]
    if not zeta and np.isclose(w2, w*w, atol=0, rtol=1e-12).any():
        raise ValueError("undamped resonance, change drive_Hz or supply damping_ratio")
    q = -(participation @ base) / (w2 - w*w + 2j*zeta*w*np.sqrt(w2))
    u = (q @ phi.T).reshape(len(w), -1, 3)
    acc = base - w[:, :, None]**2 * u
    return dict(drive_Hz=frequencies.tolist(), relative_real_m=u.real.tolist(),
                relative_imag_m=u.imag.tolist(), absolute_accel_real_m_s2=acc.real.tolist(),
                absolute_accel_imag_m_s2=acc.imag.tolist())


def _full_system(nodes_m, tetrahedra, materials, material_ids, fixed, frame):
    n = len(nodes_m)
    if not isinstance(frame, str) or not frame.strip() or not n:
        raise ValueError("provide named frame and xyz nodes")
    x = _array(nodes_m, (n, 3), "nodes_m")
    free = np.setdiff1d(np.arange(3*n), _indices(fixed, 3*n, "fixed"))
    if not free.size:
        raise ValueError("provide at least one free DOF")
    K, M, total = _assemble(x, tetrahedra, materials, material_ids)
    return free, K, M, total


def _sparse_system(*args, **kwargs):
    free, K, M, total = _full_system(*args, **kwargs)
    grid = np.ix_(free, free)
    k, m = K[grid], M[grid]
    return free, k, m, M, total


def _system(*args, **kwargs):
    free, k, m, M, total = _sparse_system(*args, **kwargs)
    k, m, M = k.toarray(), m.toarray(), M.toarray()
    if np.linalg.matrix_rank(k) < len(free):
        raise ValueError("check fixed DOFs, rigid motion and mesh conditioning")
    return free, k, m, M, total


def solve(nodes_m, tetrahedra, materials, material_ids, fixed, frame,
          modes=1, drive_Hz=None, base_m_s2=None, damping_ratio=0):
    """Lowest fixed-support modes, optionally driven by uniform base acceleration."""
    n = len(nodes_m)
    free, k, m, M, total = _system(nodes_m, tetrahedra, materials, material_ids, fixed, frame)
    if type(modes) is not int or not 1 <= modes <= free.size:
        raise ValueError("modes must be positive and no greater than free DOF count")
    w2, v = eigh(k, m, subset_by_index=(0, modes-1))
    if (w2 <= 0).any():
        raise ValueError("nonpositive eigenvalue, check supports and material properties")
    lhs, rhs = k @ v, (m @ v)*w2
    residual = np.linalg.norm(lhs - rhs, axis=0) / (
        np.linalg.norm(lhs, axis=0) + np.linalg.norm(rhs, axis=0))
    phi = np.zeros((3*n, modes))
    phi[free] = v
    # Full mass matrix includes the base acceleration of constrained nodes.
    participation = phi.T @ M @ np.tile(np.eye(3), (n, 1))
    result = dict(frame=frame, mass_kg=total, frequency_Hz=(np.sqrt(w2)/(2*np.pi)).tolist(),
                  mode_shapes=phi.T.reshape(modes, n, 3).tolist(),
                  relative_residual=residual.tolist(),
                  participation_sqrt_kg=participation.tolist(),
                  effective_mass_kg=(participation**2).tolist())
    if drive_Hz is not None:
        result.update(_harmonic(w2, phi, participation, drive_Hz, base_m_s2, damping_ratio))
    elif base_m_s2 is not None or damping_ratio != 0:
        raise ValueError("provide drive_Hz for harmonic response")
    return result
