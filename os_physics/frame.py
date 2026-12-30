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
            delta_K=0, gradient_K_m=0, pretension_N=0):
    E, A, I, rho, alpha, delta, gradient, tension = _array(
        [E_Pa, area_m2, I_m4, rho_kg_m3, alpha_per_K, delta_K, gradient_K_m,
         pretension_N], (8,), "member properties")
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
    N, B = E*A*alpha*delta - tension, -E*I*alpha*gradient
    f = m @ np.tile(rotation @ np.r_[gravity, 0.], 2)
    f += [-N, 0, -B, N, 0, B]
    return transform, k, m, f, A


def _apply_anchors(xy, anchors, force, constraints):
    """Resolve geometry before assembling and retain the offsets for audit."""
    resolved = {}
    springs = np.zeros_like(force)
    if anchors is None:
        return resolved, springs
    if not isinstance(anchors, dict):
        raise ValueError("anchors must map names to specifications")
    for name, spec in anchors.items():
        if not isinstance(name, str) or not name.strip() or not isinstance(spec, dict):
            raise ValueError("each anchor requires a name and object")
        allowed = {"point_m", "tolerance_m", "fixed_axes", "load_N_Nm", "spring"}
        if spec.keys() - allowed:
            raise ValueError(f"anchor {name}: unknown keys {spec.keys() - allowed}")
        point = _array(spec.get("point_m"), (2,), f"{name} point_m")
        tol = _array(spec.get("tolerance_m"), (), f"{name} tolerance_m")
        distance = np.linalg.norm(xy - point, axis=1)
        hits = np.flatnonzero(distance <= tol)
        if tol < 0 or hits.size != 1:
            raise ValueError(f"anchor {name} matches {hits.size} nodes, "
                             "check geometry and nonnegative tolerance_m")
        node = int(hits[0])
        resolved[name] = dict(node=node, point_m=xy[node].tolist(),
                              distance_m=float(distance[node]))
        axes = _indices(spec.get("fixed_axes", []), 3, f"{name} fixed_axes")
        constraints[3*node + axes] = True
        row = slice(3*node, 3*node+3)
        force[row] += _array(spec.get("load_N_Nm", [0]*3), (3,), f"{name} load_N_Nm")
        spring = _array(spec.get("spring", [0]*3), (3,), f"{name} spring")
        if np.any(spring < 0):
            raise ValueError(f"anchor {name} needs nonnegative spring stiffness")
        springs[row] += spring
    return resolved, springs


def assemble(nodes_m, elements, fixed=(), loads=None, gravity_m_s2=(0, 0), anchors=None):
    """Return full K, M, force, free DOF indices and member recovery records."""
    return _assemble(nodes_m, elements, fixed, loads, gravity_m_s2, anchors)[:5]


def _assemble(nodes_m, elements, fixed, loads, gravity_m_s2, anchors):
    n = len(nodes_m)
    xy = _array(nodes_m, (n, 2), "nodes_m")
    gravity = _array(gravity_m_s2, (2,), "gravity_m_s2")
    size = 3*n
    constraints = np.zeros(size, dtype=bool)
    constraints[_indices(fixed, size, "fixed")] = True
    F = np.zeros(size) if loads is None else _array(loads, (n, 3), "loads").flatten()
    resolved, springs = _apply_anchors(xy, anchors, F, constraints)
    free = np.flatnonzero(~constraints)
    K = np.diag(springs)
    M = np.zeros_like(K)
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
    return K, M, F, free, records, resolved, springs


def _fibres(element, xy, T, gravity, forces, y_pair, stations):
    """Cut equilibrium in local axes, including axial and transverse body loads."""
    y = _array(y_pair, (2,), "fibre_y_m")
    if not y[0] < 0 < y[1]:
        raise ValueError("fibre_y_m needs negative and positive local y distances")
    s = np.asarray(stations, dtype=float)
    if s.ndim != 1 or not np.isfinite(s).all() or np.any((s < 0) | (s > 1)):
        raise ValueError("stations must be fractions of member length between 0 and 1")
    length = np.linalg.norm(xy[1] - xy[0])
    A, I = float(element["area_m2"]), float(element["I_m4"])
    qx, qy = float(element["rho_kg_m3"]) * A * (T[:2, :2] @ gravity)
    fx, fy, mz = forces[:3]
    # Normal stress is quadratic in x. Its derivative can vanish at
    # different stations on each fibre for an inclined member.
    cuts = [0., length, *(s*length)]
    if qy != 0:
        for yi in y:
            root = -(fy + qx*I/(A*yi))/qy
            if 0 < root < length and np.min(np.abs(np.asarray(cuts) - root)) > 8*np.spacing(length):
                cuts.append(root)
    x = np.unique(cuts)
    axial = -fx - qx*x
    moment = -mz + fy*x + qy*x*x/2
    stress = axial[:, None]/A - moment[:, None]*y/I
    return dict(x_m=x.tolist(), fibre_y_m=y.tolist(), axial_N=axial.tolist(),
                bending_Nm=moment.tolist(), normal_Pa=stress.tolist(),
                min_Pa=float(stress.min()), max_Pa=float(stress.max()))


def _section_requests(elements):
    elements = [dict(element) for element in elements]
    fibres = []
    for element in elements:
        if "fibre_y_m" in element and element["fibre_y_m"] is None:
            raise ValueError("provide fibre_y_m or omit it")
        if "stations" in element and "fibre_y_m" not in element:
            raise ValueError("stations requires fibre_y_m")
        fibres.append((element.pop("fibre_y_m", None), element.pop("stations", ())))
    return elements, fibres


def _member_results(nodes_m, elements, fibres, records, gravity_m_s2, u):
    """Recover local actions and requested cuts at an equilibrated displacement."""
    ends, stress, sections = [], [], []
    xy = np.asarray(nodes_m, dtype=float)
    gravity = np.asarray(gravity_m_s2, dtype=float)
    for element, (y, stations), (dofs, T, k, f, area) in zip(elements, fibres, records):
        forces = k @ (T @ u[dofs]) - f
        ends.append(forces.tolist())
        sections.append(None if y is None else _fibres(
            element, xy[dofs[::3]//3], T, gravity, forces, y, stations))
        stress.append(float((forces[3] - forces[0]) / (2*area)))
    return dict(axial_stress_Pa=stress, local_end_N_Nm=ends, sections=sections)


def solve(nodes_m, elements, fixed=(), loads=None, gravity_m_s2=(0, 0), modes=0,
          anchors=None):
    """Solve static equilibrium and optionally undamped unstressed modes."""
    elements, fibres = _section_requests(elements)
    K, M, F, free, records, resolved, springs = _assemble(
        nodes_m, elements, fixed, loads, gravity_m_s2, anchors)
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
    return dict(displacement_m_rad=u.reshape(-1, 3).tolist(),
                reaction_N_Nm=reaction.reshape(-1, 3).tolist(),
                anchors=resolved, spring_N_Nm=(-springs*u).reshape(-1, 3).tolist(),
                **_member_results(nodes_m, elements, fibres, records, gravity_m_s2, u),
                frequency_Hz=frequency,
                mode_shapes=shapes.reshape(modes, len(nodes_m), 3).tolist())
