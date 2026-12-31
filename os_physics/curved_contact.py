"""Small-strain P2 solids with frictionless contact on a developed cylinder."""
from itertools import combinations, pairwise

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import spsolve

from . import _sparse, assembly, overlap, quadratic_heat, solid, surface_contact


def _basis(w):
    i, j = np.triu_indices(w.shape[1], 1)
    return np.column_stack((w*(2*w-1), 4*w[:, i]*w[:, j]))


def _volume_rule(order):
    # Duffy map from the unit cube. Order 5 integrates the curved mass
    # (degree 4 times the cubic determinant) exactly.
    q, w = np.polynomial.legendre.leggauss(order)
    u, v, t = np.array(np.meshgrid(*([(1+q)/2]*3))).reshape(3, -1)
    weights = np.prod(np.meshgrid(*([w/2]*3)), axis=0).ravel()*(1-u)**2*(1-v)
    bary = np.column_stack((u, (1-u)*v, (1-u)*(1-v)*t, (1-u)*(1-v)*(1-t)))
    return bary, weights


def _gradient(w):
    g = np.vstack((-np.ones(3), np.eye(3)))
    i, j = np.triu_indices(4, 1)
    return np.concatenate(((4*w[..., None]-1)*g,
                           4*(w[:, i, None]*g[j]+w[:, j, None]*g[i])), axis=1)


def _bulk(x, cells, materials, ids, order):
    bary, weights = _volume_rule(order)
    shape = _basis(bary)
    grad = _gradient(bary)
    check = _gradient(np.eye(4))
    matrices, coupling, heat, storage, sources, volumes = [], [], [], [], [], []
    for cell, index in zip(cells, ids):
        mat = materials[index]
        C = solid._constitutive(mat["E_Pa"], mat["nu"], None)
        alpha = mat.get("alpha_per_K", 0.)
        k, cap = mat["k_W_mK"], mat["capacity_J_m3K"]
        if not (0 < k < np.inf and 0 < cap < np.inf and np.isfinite(alpha)
                and np.isfinite(C).all()):
            raise ValueError("check material coefficients")
        coords = x[cell]-x[cell[0]]
        jac = coords.T @ grad
        det = np.linalg.det(jac)
        if min(det) <= 0 or min(np.linalg.det(coords.T @ check)) <= 0:
            raise ValueError("inverted curved tetrahedron, refine angular mesh")
        dv = weights*det
        volumes.append(dv.sum())
        physical = grad @ np.linalg.inv(jac)
        B = solid._strain_matrix(physical)
        bt = B.transpose(0, 2, 1) @ C
        matrices.append(np.sum(dv[:, None, None]*(bt @ B), axis=0))
        coupling.append((bt[:, :, :3].sum(axis=2)*dv[:, None]).T @ shape * alpha)
        heat.append(k*np.sum(dv[:, None, None]*(physical @ physical.transpose(0, 2, 1)), axis=0))
        storage.append(cap*shape.T @ (shape*dv[:, None]))
        sources.append(dv @ shape)
    dofs = (3*cells[..., None]+np.arange(3)).reshape(len(cells), -1)
    return (_sparse.matrix(dofs, matrices, 3*len(x)), dofs, np.array(coupling),
            _sparse.matrix(cells, heat, len(x)), _sparse.matrix(cells, storage, len(x)),
            np.array(sources), np.array(volumes))


def _contact(nodes, cells, faces, other, cylinder, level, tolerance_m, overlap_m2):
    read = assembly._patch_reader(nodes, cells)
    a, left = read(faces)
    b, right = read(other)
    if np.intersect1d(left, right).size:
        raise ValueError("give two separate surfaces")
    report, _ = quadratic_heat._cylinder(a, b, cylinder, tolerance_m, overlap_m2 is None)
    if overlap_m2 is not None and not (0 < overlap_m2 < np.inf and
            abs(report["area_m2"]-overlap_m2) <= 1e-9*overlap_m2):
        raise ValueError("check developed overlap_m2")
    edges = sorted({tuple(sorted(e)) for cell in cells for e in combinations(cell, 2)})
    lookup = {e: i for i, e in enumerate(edges, len(nodes))}

    def expand(rows):
        return np.array([list(row)+[lookup[tuple(sorted(e))] for e in combinations(row, 2)]
                         for row in rows])

    x = np.vstack((nodes, nodes[np.array(edges)].mean(axis=1)))
    origin, axis, radial = (np.array(cylinder[k]) for k in ("origin_m", "axis", "radial"))
    mids = np.unique(expand(np.vstack((left, right)))[:, 3:])
    offset = x[mids]-origin
    along = np.outer(offset @ axis, axis)
    r = offset-along
    x[mids] = origin+along+cylinder["radius_m"]*r/np.linalg.norm(r, axis=1)[:, None]
    rows = report["samples"]
    rule = surface_contact._interior(level)
    pull = rule @ np.linalg.inv(overlap.TRIANGLE_RULE)
    areas = np.repeat([3*s["weight_m2"]/len(rule) for s in rows], len(rule))

    def trace(key, triangles):
        bary = (pull @ np.array([s[key+"_shape"] for s in rows])).reshape(-1, 3)
        face = triangles[np.repeat([s[key+"_face"] for s in rows], len(rule))]
        return face, bary, expand(face), _basis(bary)

    face, bary, i, first = trace("a", left)
    _, _, j, second = trace("b", right)
    # Compute radial directions from lifted chart angles, independent of
    # the two polynomial approximations to the same ideal interface.
    p = nodes[face]-origin
    tangent = np.cross(axis, radial)
    angles = np.arctan2(p @ tangent, p @ radial)
    angles -= 2*np.pi*np.rint((angles-angles[:, :1])/(2*np.pi))
    theta = (angles*bary).sum(axis=1)
    normals = np.outer(np.cos(theta), radial)+np.outer(np.sin(theta), tangent)
    sign = np.sign(np.sum(np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0])*normals, axis=1))
    normals *= sign[:, None]
    separation = (np.einsum("ij,ijk->ik", first, x[i])-np.einsum("ij,ijk->ik", second, x[j]))
    indices, values = np.hstack((i, j)), np.hstack((first, -second))
    row = np.broadcast_to(np.arange(len(i))[:, None], indices.shape)
    jump = coo_matrix((values.ravel(), (row.ravel(), indices.ravel())),
                      shape=(len(i), len(x))).tocsr()
    normal = coo_matrix(((values[..., None]*normals[:, None]).ravel(),
                         (np.repeat(row.ravel(), 3),
                          (3*indices[..., None]+np.arange(3)).ravel())),
                        shape=(len(i), 3*len(x))).tocsr()
    return (x, edges, expand(cells), jump, normal, normals, areas,
            separation)


def _balance(K, free, load, G, area, kn, bias, tolerance, iterations):
    base = K[free][:, free]
    reduced = G[:, free]
    u = np.zeros(len(load))
    if free.size:
        u[free] = _sparse.factor(base, "restrain both detached bodies")(load[free])
    for _ in range(iterations):
        signed = bias+kn*(G @ u)
        pressure = np.maximum(0., signed)
        residual = K @ u + G.T @ (area*pressure)-load
        if np.max(abs(residual[free]), initial=0.) <= tolerance:
            return u, residual, signed, pressure
        tangent = base + reduced.T @ diags(area*kn*(signed > 0)) @ reduced
        u[free] -= spsolve(tangent, residual[free])
    raise RuntimeError("normal contact equilibrium unresolved")


def solve(nodes_m, tetrahedra, material_ids, materials, frame, fixed, faces, other,
          cylinder, times_s, reference_K, initial_K, kn_Pa_m, slope_W_m2K_Pa,
          *, steps=None, background_W_m2K=0., interior_level=0, volume_order=5,
          tolerance_m=1e-10, overlap_m2=None, tolerance_N=1e-8, tolerance_K=1e-7,
          relaxation=1., max_iterations=50):
    """Solve two curved elastic bodies and heat jointly at each interval end."""
    nodes, cells, ids = np.asarray(nodes_m, float), np.asarray(tetrahedra), np.asarray(material_ids)
    clock = np.array(times_s, float)
    if (nodes.ndim != 2 or nodes.shape[1] != 3 or not np.isfinite(nodes).all()
            or cells.ndim != 2 or cells.shape[1] != 4 or cells.dtype.kind not in "iu"
            or not len(cells) or not np.array_equal(np.unique(cells), np.arange(len(nodes)))
            or ids.shape != (len(cells),) or ids.dtype.kind not in "iu" or ids.min() < 0
            or ids.max() >= len(materials) or not isinstance(frame, str) or not frame):
        raise ValueError("check mesh, material ids and frame")
    if (type(interior_level) is not int or interior_level < 0 or type(volume_order) is not int
            or volume_order < 5 or type(max_iterations) is not int or max_iterations < 1
            or not 0 < relaxation <= 1 or clock.ndim != 1 or len(clock) < 2
            or not np.isfinite(clock).all() or min(np.diff(clock)) <= 0
            or not all(0 < v < np.inf for v in (initial_K, reference_K, tolerance_N, tolerance_K, kn_Pa_m))
            or not all(0 <= v < np.inf for v in (slope_W_m2K_Pa, background_W_m2K, tolerance_m))):
        raise ValueError("check time, integration, temperature and contact parameters")
    if steps is None:
        steps = [{} for _ in clock[1:]]
    if len(steps) != len(clock)-1:
        raise ValueError("give one step per interval")
    x, edges, elements, J, G, normals, area, separation = _contact(
        nodes, cells, faces, other, cylinder, interior_level, tolerance_m, overlap_m2)
    fixed = np.asarray(fixed)
    if (fixed.ndim != 1 or fixed.dtype.kind not in "iu" or not len(fixed)
            or min(fixed) < 0 or max(fixed) >= 3*len(x)):
        raise ValueError("give restrained xyz degrees of freedom")
    free = np.setdiff1d(np.arange(3*len(x)), fixed)
    K, dofs, expansion, H, M, sources, volumes = _bulk(x, elements, materials, ids, volume_order)
    old = np.full(len(x), initial_K-reference_K, float)
    history = []
    for step, (start, end) in zip(steps, pairwise(clock)):
        if set(step)-{"generation_W_m3", "loads_N", "gap_m", "preload_Pa"}:
            raise ValueError("unknown curved contact step input")
        bias = step.get("preload_Pa", 0.)-kn_Pa_m*step.get("gap_m", 0.)
        loads = np.asarray(step.get("loads_N", np.zeros_like(x)), float)
        q = np.broadcast_to(step.get("generation_W_m3", 0.), volumes.shape)
        if (loads.shape != x.shape or not np.isfinite(loads).all()
                or not np.isfinite(q).all() or not np.isfinite(bias)):
            raise ValueError("check finite heat, preload, gap and P2 loads")
        power = np.zeros(len(x))
        np.add.at(power, elements, q[:, None]*sources)
        guess = old.copy()
        A = M/(end-start)
        for iteration in range(1, max_iterations+1):
            force = loads.ravel().copy()
            np.add.at(force, dofs, np.einsum("ijk,ik->ij", expansion, guess[elements]))
            u, reaction, signed, pressure = _balance(K, free, force, G, area, kn_Pa_m,
                                                      bias, tolerance_N, max_iterations)
            h = area*(background_W_m2K+slope_W_m2K_Pa*pressure)
            d = spsolve(H+A+J.T @ diags(h) @ J, power+A @ old)
            if not np.isfinite(d).all() or min(d)+reference_K <= 0:
                raise RuntimeError("unresolved or nonpositive nodal temperature")
            error = float(max(abs(d-guess)))
            if error <= tolerance_K:
                break
            guess += relaxation*(d-guess)
        else:
            raise RuntimeError(f"curved feedback unresolved at {end} s")
        stored = A @ (d-old)
        history.append(dict(time_s=end, temperature_K=(d+reference_K).tolist(),
                            mechanical_delta_K=guess.tolist(), displacement_m=u.reshape(-1, 3).tolist(),
                            reaction_N=reaction.reshape(-1, 3).tolist(), signed_Pa=signed.tolist(),
                            force_on_a_N=(-(area*pressure) @ normals).tolist(),
                            contact_couple_N_m=(-(area*pressure) @ np.cross(separation, normals)).tolist(),
                            pressure_integral_N=float(area @ pressure),
                            pressed_m2=float(area[pressure > 0].sum()), conductance_W_K=float(h.sum()),
                            contact_W=float(h @ (J @ d)), storage_W=float(stored.sum()),
                            input_W=float(q @ volumes), imbalance_W=float(q @ volumes-stored.sum()),
                            coupling_iterations=iteration, mismatch_K=error))
        old = d
    return dict(frame=frame, nodes_m=x.tolist(), mid_edges=np.array(edges).tolist(),
                cell_volume_m3=volumes.tolist(), history=history, area_m2=float(area.sum()),
                trace_mismatch_m=float(np.linalg.norm(separation, axis=1).max()), weight_m2=area.tolist(), normal=normals.tolist())
