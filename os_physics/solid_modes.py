"""Consistent-mass small-vibration modes of tetrahedral solids."""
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


def _check_count(count, w2):
    if type(count) is not int or not 1 <= count <= len(w2):
        raise ValueError("use a positive mode count up to the free DOF count")
    if count < len(w2) and np.isclose(w2[count-1], w2[count], rtol=1e-10, atol=0):
        raise ValueError(f"{count} splits a repeated mode, include the full cluster")


def _harmonic_drive(drive_Hz, base_m_s2, base_imag_m_s2=None):
    """A uniform xyz acceleration with exp(+iωt) convention."""
    frequencies = np.asarray(drive_Hz, float)
    if (frequencies.ndim != 1 or not frequencies.size or (frequencies < 0).any()
            or not np.isfinite(frequencies).all()):
        raise ValueError("drive_Hz needs nonnegative frequencies")
    base = _array(base_m_s2, (3,), "base_m_s2")
    if base_imag_m_s2 is not None:
        quadrature = _array(base_imag_m_s2, (3,), "base_imag_m_s2")
        if quadrature.any():
            if (frequencies == 0).any():
                raise ValueError("nonzero base_imag_m_s2 requires positive drive_Hz")
            base = base + 1j*quadrature
    return frequencies, base


def _harmonic(w2, phi, participation, drive_Hz, base_m_s2, damping_ratio, base_imag_m_s2=None):
    frequencies, base = _harmonic_drive(drive_Hz, base_m_s2, base_imag_m_s2)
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


def _partition_system(*args, dense, **kwargs):
    free, K, M, total = _full_system(*args, **kwargs)
    grid = np.ix_(free, free)
    k, m = K[grid], M[grid]
    if dense:
        k, m = k.toarray(), m.toarray()
        if np.linalg.matrix_rank(k) < len(free):
            raise ValueError("check fixed DOFs, rigid motion and mesh conditioning")
    return free, k, m, K, M, total


def _sparse_system(*args, **kwargs):
    free, k, m, _, M, total = _partition_system(*args, dense=False, **kwargs)
    return free, k, m, M, total


def _system(*args, **kwargs):
    free, k, m, _, M, total = _partition_system(*args, dense=True, **kwargs)
    return free, k, m, M.toarray(), total


def _quadratic_mass():
    """Exact P2 mass divided by density and volume, in solid._assemble order."""
    from math import factorial
    from .solid import _PAIRS
    # Homogenize all shapes to degree two: N_i = l_i^2 - sum_{j!=i} l_i l_j.
    terms = [(i, i) for i in range(4)] + list(_PAIRS)
    change = np.eye(10)
    for edge, (a, b) in enumerate(_PAIRS, 4):
        change[a, edge] = change[b, edge] = -1
        change[edge, edge] = 4
    # Volume mean of a degree-four monomial = 3! prod(alpha_i!) / 7!.
    gram = np.array([[np.prod([factorial((a+b).count(i)) for i in range(4)])
                      for b in terms] for a in terms])
    return np.kron(change @ gram @ change.T / 840, np.eye(3))


def _inertia_system(nodes_m, tetrahedra, materials, material_ids, fixed, frame, order):
    from .solid import _assemble as elastic_system
    if not isinstance(frame, str) or not frame.strip():
        raise ValueError("provide named frame")
    if order == 1:
        free, K, M, total = _full_system(nodes_m, tetrahedra, materials, material_ids, fixed, frame)
        edges = None
    else:
        _, K, _, free, records, edges = elastic_system(
            nodes_m, tetrahedra, materials, material_ids, fixed, frame, order=2)
        if not free.size:
            raise ValueError("provide at least one free DOF")
        masses = np.array([row[-1]*materials[idx].get("rho_kg_m3", 0)
                           for row, idx in zip(records, material_ids)])
        if not np.isfinite(masses).all() or min(masses) <= 0:
            raise ValueError("each material needs positive rho_kg_m3")
        total = float(masses.sum())
        M = _sparse.matrix([row[0] for row in records], masses[:, None, None]*_quadratic_mass(),
                           K.shape[0])
        if np.any(M.diagonal() <= 0):
            raise ValueError("connect every node to at least one tetrahedron")
    return free, K, M, total, edges


def solve(nodes_m, tetrahedra, materials, material_ids, fixed, frame,
          modes=1, drive_Hz=None, base_m_s2=None, damping_ratio=0, order=1, foundations=(),
          *, base_imag_m_s2=None):
    """Lowest fixed-support modes, optionally driven by uniform base acceleration."""
    if type(order) is not int or order not in (1, 2):
        raise ValueError("order must be 1 or 2")
    args = nodes_m, tetrahedra, materials, material_ids, fixed, frame
    dense = order == 1 and not foundations
    if dense:
        free, k, m, M, total = _system(*args)
        edges = None
    else:
        from .solid import _foundation
        free, K, M, total, edges = _inertia_system(*args, order)
        if foundations:
            K = K + _foundation(np.asarray(nodes_m, float), np.asarray(tetrahedra),
                                edges, foundations, K.shape[0])
        grid = np.ix_(free, free)
        k, m = K[grid], M[grid]
        _sparse.factor(k, "check fixed DOFs, rigid motion and mesh conditioning")
    n = M.shape[0]//3
    if type(modes) is not int or not 1 <= modes <= free.size:
        raise ValueError("modes must be positive and no greater than free DOF count")
    # A harmonic response depends on the retained subspace. Look one mode
    # beyond the cut, leaving eigenvector-only requests unchanged.
    requested = min(modes + int(drive_Hz is not None), free.size)
    if dense:
        w2, v = eigh(k, m, subset_by_index=(0, requested-1))
    elif modes+1 < free.size:
        from scipy.sparse.linalg import eigsh
        start = np.random.default_rng(0).standard_normal(free.size)
        w2, v = eigsh(k, M=m, k=requested, sigma=0., which="LM", v0=start)
    else:
        w2, v = eigh(k.toarray(), m.toarray(), subset_by_index=(0, requested-1))
    if (w2 <= 0).any():
        raise ValueError("nonpositive eigenvalue, check supports and material properties")
    if requested > modes:
        _check_count(modes, w2)
        w2, v = w2[:modes], v[:, :modes]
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
    if edges is not None:
        result["mid_edges"] = np.asarray(edges).tolist()
    if drive_Hz is not None:
        result.update(_harmonic(w2, phi, participation, drive_Hz, base_m_s2, damping_ratio,
                                base_imag_m_s2))
    elif base_m_s2 is not None or base_imag_m_s2 is not None or damping_ratio != 0:
        raise ValueError("provide drive_Hz for harmonic response")
    return result
