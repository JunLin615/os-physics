"""Small-strain P2 solids with frictional contact on cylinders and height graphs."""
from itertools import combinations, pairwise

import numpy as np
from scipy.sparse import bsr_matrix, coo_matrix, diags, kron, vstack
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
            raise ValueError("inverted curved tetrahedron, refine mesh")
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


def _geometry(nodes, cells):
    edges = sorted({tuple(sorted(e)) for cell in cells for e in combinations(cell, 2)})
    lookup = {e: i for i, e in enumerate(edges, len(nodes))}

    def expand(rows):
        return np.array([list(row)+[lookup[tuple(sorted(e))] for e in combinations(row, 2)]
                         for row in rows])

    x = np.vstack((nodes, nodes[np.array(edges)].mean(axis=1)))
    return x, edges, expand


def _graph(a, b, axis, full):
    """Clip in an orthonormal plane perpendicular to the height axis."""
    if axis.shape != (3,) or not np.isfinite(axis).all() or abs(axis @ axis-1) > 1e-12:
        raise ValueError("give a unit graph_axis")
    u = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    u /= np.linalg.norm(u)
    v = np.cross(axis, u)
    origin = a["nodes_m"][0]

    def plane(mesh):
        r = mesh["nodes_m"]-origin
        return dict(nodes_m=np.column_stack((r @ u, r @ v, np.zeros(len(r)))),
                    triangles=mesh["triangles"])

    return overlap.solve("graph", plane(a), plane(b), samples=True, require_full=full)


def _check_heights(x, expand, left, right, rows, tolerance_m):
    # Bound the entire quadratic mismatch on each clipped triangle by
    # the convex hull of its Bernstein controls. Interior samples alone
    # can all vanish for a nonzero quadratic.
    i, j = np.triu_indices(3, 1)
    check = np.vstack((np.eye(3), .5*(np.eye(3)[i]+np.eye(3)[j])))
    pull = check @ np.linalg.inv(overlap.TRIANGLE_RULE)
    origin = x[left[0, 0]]

    def points(key, triangles):
        ids = expand(triangles)[[s[key+"_face"] for s in rows]]
        bary = pull @ np.asarray([s[key+"_shape"] for s in rows])
        return _basis(bary.reshape(-1, 3)).reshape(-1, 6, 6) @ (x[ids]-origin)

    controls = points("a", left)-points("b", right)
    controls[:, 3:] = 2*controls[:, 3:]-.5*(controls[:, i]+controls[:, j])
    if np.max(np.linalg.norm(controls, axis=2)) > tolerance_m:
        raise ValueError("graph trace mismatch bound exceeds tolerance_m")


def _contact(nodes, read, x, expand, edge_nodes, projected, level, tolerance_m, *,
             faces, other, cylinder=None, graph_axis=None, overlap_m2=None):
    a, left = read(faces)
    b, right = read(other)
    if np.intersect1d(left, right).size:
        raise ValueError("give two separate surfaces")
    if (graph_axis is None) == (cylinder is None):
        raise ValueError("choose exactly one of cylinder and graph_axis")
    if graph_axis is None:
        report, _ = quadratic_heat._cylinder(a, b, cylinder, tolerance_m, overlap_m2 is None)
    else:
        axis = np.asarray(graph_axis, float)
        report = _graph(a, b, axis, overlap_m2 is None)
    if overlap_m2 is not None and not (0 < overlap_m2 < np.inf and
            abs(report["area_m2"]-overlap_m2) <= 1e-9*overlap_m2):
        raise ValueError("check chart overlap_m2")
    rows = report["samples"]
    mids = np.unique(expand(np.vstack((left, right)))[:, 3:])
    middle = nodes[edge_nodes[mids-len(nodes)]].mean(axis=1)
    if graph_axis is not None:
        # In-plane control points must preserve the affine chart even
        # when the caller allows a large normal mismatch between sides.
        offset = x[mids]-middle
        scale = np.maximum(np.linalg.norm(x[mids], axis=1),
                           np.linalg.norm(nodes[edge_nodes[mids-len(nodes)]], axis=2).max(axis=1))
        limit = np.minimum(tolerance_m, 1e-12*scale)
        if np.any(np.linalg.norm(np.cross(offset, axis), axis=1) > limit):
            raise ValueError("graph edge midpoint must move only along graph_axis")
        _check_heights(x, expand, left, right, rows, tolerance_m)
    else:
        origin, axis, radial = (np.array(cylinder[k]) for k in ("origin_m", "axis", "radial"))
        offset = middle-origin
        along = np.outer(offset @ axis, axis)
        r = offset-along
        points = origin+along+cylinder["radius_m"]*r/np.linalg.norm(r, axis=1)[:, None]
        if np.any(projected[mids] & (np.linalg.norm(points-x[mids], axis=1) > tolerance_m)):
            raise ValueError("curved edge conflicts with cylinder")
        x[mids] = points
    projected[mids] = True
    rule = surface_contact._interior(level)
    pull = rule @ np.linalg.inv(overlap.TRIANGLE_RULE)
    areas = np.repeat([3*s["weight_m2"]/len(rule) for s in rows], len(rule))

    def trace(key, triangles):
        bary = (pull @ np.array([s[key+"_shape"] for s in rows])).reshape(-1, 3)
        face = triangles[np.repeat([s[key+"_face"] for s in rows], len(rule))]
        return face, bary, expand(face), _basis(bary)

    face, bary, i, first = trace("a", left)
    _, _, j, second = trace("b", right)
    if graph_axis is not None:
        grad = _gradient(np.column_stack((bary, np.zeros(len(bary)))))[:, [0,1,2,4,5,7], :2]
        jac = (x[i]-x[i[:, :1]]).transpose(0, 2, 1) @ grad
        cross = np.cross(jac[:, :, 0], jac[:, :, 1])
        metric = np.linalg.norm(cross, axis=1)
        normals = cross/metric[:, None]
        areas *= metric/abs(cross @ axis)
    else:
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
    side_a = coo_matrix((first.ravel(), (row[:, :6].ravel(), i.ravel())),
                        shape=jump.shape).tocsr()
    return jump, normals, areas, separation, i[:, :3], j[:, :3], side_a


def _common_point(nodes, cells, faces, delta):
    """Affine displacement increments from each parent to a shared point."""
    parents = {tuple(sorted(f)): cell for cell in cells for f in combinations(cell, 3)}
    ids = np.asarray([parents[tuple(sorted(face))] for face in faces])
    v = nodes[ids]
    coordinates = (v[:, 1:]-v[:, :1]).transpose(0, 2, 1)
    weights = np.linalg.solve(coordinates, delta[..., None])[..., 0]
    return ids, np.column_stack((-weights.sum(axis=1), weights))


def _mechanics(nodes, cells, x, jump, normals, separation, sides, common):
    trace = jump
    if common:
        # Move A by -separation/2 and B by +separation/2. B enters
        # the displacement jump with a minus sign.
        for faces in sides:
            ids, weights = _common_point(nodes, cells, faces, -separation/2)
            rows = np.broadcast_to(np.arange(len(faces))[:, None], ids.shape)
            trace = trace + coo_matrix((weights.ravel(), (rows.ravel(), ids.ravel())),
                                       shape=jump.shape)
    m = trace.tocoo()
    normal = coo_matrix(((m.data[:, None]*normals[m.row]).ravel(),
                         (np.repeat(m.row, 3), (3*m.col[:, None]+np.arange(3)).ravel())),
                        shape=(len(normals), 3*len(x))).tocsr()
    return normal, trace @ x, trace


def _bath(read, x, expand, count, order, *, faces, h_W_m2K, bath_K):
    """Integrate a Robin condition with the curved surface metric."""
    _, triangles = read(faces)
    indices = expand(triangles)
    temp = np.broadcast_to(np.asarray(bath_K, float), (count,))
    if not (0 < h_W_m2K < np.inf and np.isfinite(temp).all() and min(temp) > 0):
        raise ValueError("give positive bath temperature and conductance")
    q, w = np.polynomial.legendre.leggauss(order)
    u, v = np.array(np.meshgrid((q+1)/2, (q+1)/2)).reshape(2, -1)
    weights = np.outer(w, w).ravel()*(1-u)/4
    bary = np.column_stack(((1-u)*(1-v), u, (1-u)*v))
    basis = _basis(bary)
    grad = _gradient(np.column_stack((bary, np.zeros(len(u)))))[:, [0,1,2,4,5,7], :2]
    blocks = []
    for ids in indices:
        jac = (x[ids]-x[ids[0]]).T @ grad
        da = weights*np.linalg.norm(np.cross(jac[:, :, 0], jac[:, :, 1]), axis=1)
        blocks.append(basis.T @ (basis*(da*h_W_m2K)[:, None]))
    operator = _sparse.matrix(indices, blocks, len(x))
    return operator, np.asarray(operator.sum(axis=1)).ravel(), temp


def _energy(area, kn, kt, signed, previous_signed, shear, previous_shear, jump, heat_J):
    """End-force work on the effective normal and tangential springs."""
    pressure = np.maximum(signed, 0.)
    normal = area*pressure**2/(2*kn)
    normal_change = normal-area*np.maximum(previous_signed, 0.)**2/(2*kn)
    normal_work = area*pressure*(signed-previous_signed)/kn
    scale = area/(2*np.where(kt > 0., kt, 1.))
    tangent = scale*np.sum(shear**2, axis=1)
    old = scale*np.sum(previous_shear**2, axis=1)
    reset = np.where(pressure == 0., old, 0.)
    work = area*np.sum(shear*jump, axis=1)
    return dict(normal_spring_J=normal, normal_change_J=normal_change,
                normal_work_J=normal_work, normal_defect_J=normal_work-normal_change,
                shear_spring_J=tangent, shear_change_J=tangent-old,
                shear_work_J=work, shear_reset_J=reset, friction_J=heat_J,
                shear_defect_J=work-(tangent-old)-reset-heat_J)


def _report(area, pressure, normals, separation, h, delta, shear, heat, split, energy):
    force = -area[:, None]*(pressure[:, None]*normals+shear)
    return dict(energy={k: float(v.sum()) for k, v in energy.items()},
                area_m2=float(area.sum()),
                force_on_a_N=force.sum(axis=0).tolist(),
                friction_W=float(heat.sum()), friction_a_W=float(heat @ split),
                contact_couple_N_m=np.cross(separation, force).sum(axis=0).tolist(),
                pressure_integral_N=float(area @ pressure),
                pressed_m2=float(area[pressure > 0].sum()), conductance_W_K=float(h.sum()),
                contact_W=float(h @ delta))


def _friction(increment, previous, normals, pressure, kn, mu, kt):
    """Backward Euler tangential spring with a moving Coulomb cap."""
    projector = np.eye(3)-normals[:, :, None]*normals[:, None, :]
    trial = previous+kt[:, None]*np.einsum("ijk,ik->ij", projector, increment)
    mag = np.linalg.norm(trial, axis=1)
    limit = mu*pressure
    direction = trial/np.where(mag > 0., mag, 1.)[:, None]
    sliding = (limit > 0.) & (mag > limit)
    shear = direction*np.minimum(limit, mag)[:, None]
    slip = np.where(sliding, (mag-limit)/np.where(kt > 0., kt, 1.), 0.)
    # The normal pressure derivative makes this Jacobian nonsymmetric.
    tangent = kt[:, None, None]*projector
    tangent[limit == 0.] = 0.
    t = direction[sliding, :, None]
    tangent[sliding] = ((limit[sliding]/mag[sliding]*kt[sliding])[:, None, None]
                        *(projector[sliding]-t*t.transpose(0, 2, 1))
                        +(mu[sliding]*kn[sliding])[:, None, None]*t*normals[sliding, None, :])
    return shear, slip, tangent


def _balance(K, free, prescribed, load, G, area, kn, bias, tolerance, iterations,
             vector, previous_u, previous_shear, normals, mu, kt):
    base = K[free][:, free]
    reduced = G[:, free]
    u = prescribed.copy()
    if free.size:
        u[free] = _sparse.factor(base, "restrain both detached bodies")((load-K @ u)[free])
    shear = np.zeros_like(normals)
    slip = np.zeros(len(area))
    for _ in range(iterations):
        signed = bias+kn*(G @ u)
        pressure = np.maximum(0., signed)
        residual = K @ u + G.T @ (area*pressure)-load
        if vector is not None:
            du = (vector @ (u-previous_u)).reshape(-1, 3)
            shear, slip, blocks = _friction(du, previous_shear, normals, pressure, kn, mu, kt)
            residual += vector.T @ (area[:, None]*shear).ravel()
        if np.max(abs(residual[free]), initial=0.) <= tolerance:
            return u, residual, signed, pressure, shear, slip
        tangent = base + reduced.T @ diags(area*kn*(signed > 0)) @ reduced
        if vector is not None:
            B = vector[:, free]
            D = bsr_matrix((area[:, None, None]*blocks, np.arange(len(area)),
                            np.arange(len(area)+1)), shape=(3*len(area),)*2)
            tangent += B.T @ D @ B
        u[free] -= spsolve(tangent, residual[free])
    raise RuntimeError("contact equilibrium unresolved")


def solve(nodes_m, tetrahedra, material_ids, materials, frame, fixed, faces, other,
          cylinder, times_s, reference_K, initial_K, kn_Pa_m, slope_W_m2K_Pa,
          *, graph_axis=None, steps=None, background_W_m2K=0., interior_level=0, volume_order=5,
          tolerance_m=1e-10, overlap_m2=None, tolerance_N=1e-8, tolerance_K=1e-7,
          relaxation=1., max_iterations=50, additional_contacts=(), baths=(),
          common_point=False, mu=0., kt_Pa_m=0., heat_fraction_a=.5, curved_edges=(),
          event_refinements=0, max_step_s=None):
    """Solve curved elastic bodies and heat jointly at each interval end."""
    nodes, cells, ids = np.asarray(nodes_m, float), np.asarray(tetrahedra), np.asarray(material_ids)
    clock = np.array(times_s, float)
    if (nodes.ndim != 2 or nodes.shape[1] != 3 or not np.isfinite(nodes).all()
            or cells.ndim != 2 or cells.shape[1] != 4 or cells.dtype.kind not in "iu"
            or not len(cells) or not np.array_equal(np.unique(cells), np.arange(len(nodes)))
            or ids.shape != (len(cells),) or ids.dtype.kind not in "iu" or ids.min() < 0
            or ids.max() >= len(materials) or not isinstance(frame, str) or not frame):
        raise ValueError("check mesh, material ids and frame")
    if (type(common_point) is not bool or type(interior_level) is not int or interior_level < 0 or type(volume_order) is not int
            or volume_order < 5 or type(max_iterations) is not int or max_iterations < 1
            or not 0 < relaxation <= 1 or clock.ndim != 1 or len(clock) < 2
            or not np.isfinite(clock).all() or min(np.diff(clock)) <= 0
            or not all(0 < v < np.inf for v in (initial_K, reference_K, tolerance_N, tolerance_K, kn_Pa_m))
            or not all(0 <= v < np.inf for v in (slope_W_m2K_Pa, background_W_m2K, tolerance_m))):
        raise ValueError("check time, integration, temperature and contact parameters")
    if (type(event_refinements) is not int or event_refinements < 0 or
            (max_step_s is not None and not 0 < max_step_s < np.inf)):
        raise ValueError("give nonnegative event_refinements and positive max_step_s")
    if steps is None:
        steps = [{} for _ in clock[1:]]
    if len(steps) != len(clock)-1:
        raise ValueError("give one step per interval")
    x, edges, expand = _geometry(nodes, cells)
    edge_nodes = np.asarray(edges)
    elements = expand(cells)
    projected = np.zeros(len(x), bool)
    lookup = {e: i for i, e in enumerate(edges, len(nodes))}
    for entry in curved_edges:
        edge = np.asarray(entry["edge"])
        point = np.asarray(entry["point_m"], float)
        if (edge.shape != (2,) or edge.dtype.kind not in "iu" or point.shape != (3,)
                or not np.isfinite(point).all() or set(entry) != {"edge", "point_m"}):
            raise ValueError("give an edge vertex pair and finite point_m")
        i = lookup.pop(tuple(sorted(edge)), None)
        if i is None:
            raise ValueError("give each existing curved edge once")
        x[i] = point
        projected[i] = True
    read = assembly._patch_reader(nodes, cells)
    specs = [dict(faces=faces, other=other, cylinder=cylinder, graph_axis=graph_axis, overlap_m2=overlap_m2,
                  kn_Pa_m=kn_Pa_m, slope_W_m2K_Pa=slope_W_m2K_Pa,
                  mu=mu, kt_Pa_m=kt_Pa_m, heat_fraction_a=heat_fraction_a,
                  background_W_m2K=background_W_m2K), *additional_contacts]
    patches, laws, ranges = [], [], []
    offset = 0
    for spec in specs:
        geometry = dict(spec)
        law = (geometry.pop("kn_Pa_m"), geometry.pop("slope_W_m2K_Pa"),
               geometry.pop("background_W_m2K", 0.), geometry.pop("mu", 0.),
               geometry.pop("kt_Pa_m", 0.), geometry.pop("heat_fraction_a", .5))
        if not (0 < law[0] < np.inf and all(0 <= v < np.inf for v in law[1:])
                and law[5] <= 1 and (law[3] == 0 or law[4] > 0)):
            raise ValueError("check contact stiffness, conductance, friction and heat split")
        patch = _contact(nodes, read, x, expand, edge_nodes, projected, interior_level, tolerance_m, **geometry)
        patches.append(patch)
        count = len(patch[2])
        ranges.append(slice(offset, offset+count))
        laws.append(np.broadcast_to(law, (count, len(law))))
        offset += count
    jumps, ns, areas, offsets, left, right, first = zip(*patches)
    J = vstack(jumps)
    normals, area, mismatch = map(np.concatenate, (ns, areas, offsets))
    sides = np.concatenate(left), np.concatenate(right)
    G, separation, trace = _mechanics(nodes, cells, x, J, normals, mismatch, sides, common_point)
    kn, slope, background, mu, kt, split = np.vstack(laws).T
    vector = kron(trace, np.eye(3), format="csr") if mu.any() else None
    heat_map = (vstack(first)-diags(1-split) @ J).T
    previous_u = np.zeros(x.size)
    previous_shear = np.zeros_like(normals)
    previous_signed = np.zeros_like(area)
    sinks = []
    fixed = np.asarray(fixed)
    if (fixed.ndim != 1 or fixed.dtype.kind not in "iu" or not len(fixed)
            or min(fixed) < 0 or max(fixed) >= 3*len(x)):
        raise ValueError("give restrained xyz degrees of freedom")
    free = np.setdiff1d(np.arange(3*len(x)), fixed)
    K, dofs, expansion, H, M, sources, volumes = _bulk(x, elements, materials, ids, volume_order)
    for bath in baths:
        operator, weights, temp = _bath(read, x, expand, len(steps), volume_order, **bath)
        H += operator
        sinks.append((weights, temp-reference_K))
    old = np.full(len(x), initial_K-reference_K, float)
    history = []
    def advance(index, start, end, depth, prescribed, bias, loads, power, q):
        nonlocal previous_u, previous_shear, previous_signed, old

        guess = old.copy()
        A = M/(end-start)
        for iteration in range(1, max_iterations+1):
            force = loads.ravel().copy()
            np.add.at(force, dofs, np.einsum("ijk,ik->ij", expansion, guess[elements]))
            u, reaction, signed, pressure, shear, slip = _balance(
                K, free, prescribed, force, G, area, kn, bias, tolerance_N, max_iterations,
                vector, previous_u, previous_shear, normals, mu, kt)
            heat = area*mu*pressure*slip/(end-start)
            h = area*(background+slope*pressure)
            d = spsolve(H+A+J.T @ diags(h) @ J, power+A @ old+heat_map @ heat)
            if not np.isfinite(d).all() or min(d)+reference_K <= 0:
                raise RuntimeError("unresolved or nonpositive nodal temperature")
            error = float(max(abs(d-guess)))
            if error <= tolerance_K:
                break
            guess += relaxation*(d-guess)
        else:
            raise RuntimeError(f"curved feedback unresolved at {end} s")
        closing = (previous_signed <= 0.) & (signed > 0.)
        opening = (previous_signed > 0.) & (signed <= 0.)
        if depth < event_refinements and (closing.any() or opening.any()):
            # Trial fields are local. Neither history nor springs have advanced.
            return False
        stored = A @ (d-old)
        losses = [float(weights @ (d-temp[index])) for weights, temp in sinks]
        fields = area, pressure, normals, separation, h, J @ d, shear, heat, split
        energy = _energy(area, kn, kt, signed, previous_signed, shear, previous_shear,
                         trace @ (u-previous_u).reshape(-1, 3), heat*(end-start))
        reports = [_report(*(v[r] for v in fields), {k: v[r] for k, v in energy.items()})
                   for r in ranges]
        history.append(dict(time_s=end, start_s=start, interval=index, refinement=depth,
                            opening_samples=np.flatnonzero(opening).tolist(),
                            closing_samples=np.flatnonzero(closing).tolist(),
                            temperature_K=(d+reference_K).tolist(),
                            mechanical_delta_K=guess.tolist(), displacement_m=u.reshape(-1, 3).tolist(),
                            reaction_N=reaction.reshape(-1, 3).tolist(), signed_Pa=signed.tolist(),
                            shear_on_b_Pa=shear.tolist(), slip_m=slip.tolist(),
                            **_report(*fields, energy), contacts=reports, bath_W=losses,
                            storage_W=float(stored.sum()), input_W=float(q @ volumes),
                            imbalance_W=float(q @ volumes+heat.sum()-sum(losses)-stored.sum()),
                            coupling_iterations=iteration, mismatch_K=error))
        previous_u, previous_shear, previous_signed = u, shear, signed
        old = d
        return True

    previous = np.zeros(x.size), np.zeros_like(area), np.zeros_like(x)
    for index, (step, (begin, finish)) in enumerate(zip(steps, pairwise(clock))):
        if set(step)-{"generation_W_m3", "loads_N", "gap_m", "preload_Pa", "fixed_m"}:
            raise ValueError("unknown curved contact step input")
        def samples(name):
            values = np.broadcast_to(np.asarray(step.get(name, 0.), float), (len(specs),))
            return np.repeat(values, [len(a) for a in areas])

        bias = samples("preload_Pa")-kn*samples("gap_m")
        prescribed = np.zeros(x.size)
        if "fixed_m" in step and len(np.unique(fixed)) != len(fixed):
            raise ValueError("give unique fixed degrees for fixed_m")
        prescribed[fixed] = step.get("fixed_m", 0.)
        if not np.isfinite(prescribed).all():
            raise ValueError("give finite prescribed displacements")
        loads = np.asarray(step.get("loads_N", np.zeros_like(x)), float)
        q = np.broadcast_to(step.get("generation_W_m3", 0.), volumes.shape)
        if (loads.shape != x.shape or not np.isfinite(loads).all()
                or not np.isfinite(q).all() or not np.isfinite(bias).all()):
            raise ValueError("check finite heat, preload, gap and P2 loads")
        power = np.zeros(len(x))
        np.add.at(power, elements, q[:, None]*sources)
        for weights, temp in sinks:
            power += weights*temp[index]
        target = prescribed, bias, loads
        count = 1 if max_step_s is None else int(np.ceil((finish-begin)/max_step_s))
        start = begin
        for i in range(1, count+1):
            stop = finish if i == count else begin+(finish-begin)*(i/count)
            pending = [(stop, 0)]
            while pending:
                end, depth = pending.pop()
                if end <= start:
                    raise ValueError("time refinement below clock resolution")
                trial = target
                if end != finish:
                    fraction = (end-begin)/(finish-begin)
                    trial = tuple((1-fraction)*lo+fraction*hi for lo, hi in zip(previous, target))
                if advance(index, start, end, depth, *trial, power, q):
                    start = end
                else:
                    pending.append((end, depth+1))
                    pending.append((start+(end-start)/2, depth+1))
        previous = target
    return dict(frame=frame, nodes_m=x.tolist(), mid_edges=np.array(edges).tolist(),
                contact_samples=[r.stop-r.start for r in ranges],
                bath_conductance_W_K=[float(w.sum()) for w, _ in sinks],
                cell_volume_m3=volumes.tolist(), history=history, area_m2=float(area.sum()),
                trace_mismatch_m=float(np.linalg.norm(mismatch, axis=1).max()),
                common_point=common_point, weight_m2=area.tolist(), normal=normals.tolist())
