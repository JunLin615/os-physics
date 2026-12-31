"""Small-motion contact of linear tetrahedral surfaces with material quadrature."""
from itertools import combinations

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, diags, eye, kron
from scipy.sparse.linalg import splu

from . import _capacity, _conductivity, _radiation, _sparse, _wall_coolant, assembly, solid


def _array(values, shape, name):
    data = np.asarray(values, float)
    if data.shape != shape or not np.isfinite(data).all():
        raise ValueError(f"expected finite {name} with shape {shape}")
    return data


def _interior(level):
    """Degree-two rule on each of 4**level similar subtriangles."""
    from .overlap import TRIANGLE_RULE
    cells = np.eye(3)[None]
    for _ in range(level):
        a, b, c = cells.transpose(1, 0, 2)
        u, v, w = (a+b)/2, (b+c)/2, (c+a)/2
        cells = np.concatenate([np.stack(t, axis=1) for t in
                                ((a, u, w), (u, b, v), (w, v, c), (u, v, w))])
    return (TRIANGLE_RULE @ cells).reshape(-1, 3)


def _interfaces(x, cells, patches, coupled, frame, partitions=None):
    # Record the opposite vertex to orient the inward normal independently of winding.
    opposite = {}
    for cell in cells:
        for face in combinations(cell, 3):
            key = tuple(sorted(face))
            opposite[key] = None if key in opposite else next(i for i in cell if i not in face)

    def exterior(face):
        if len(face) != 3 or any(type(i) is not int for i in face):
            raise ValueError("provide three vertex indices")
        key = tuple(sorted(face))
        tip = opposite.pop(key, None)
        if tip is None:
            raise ValueError("each contact triangle must be exterior and used once")
        a, b, c = x[list(face)]
        vector = np.cross(b-a, c-a)
        area = np.linalg.norm(vector)/2
        return area, np.sign(vector @ (x[tip]-a))*vector/(2*area)

    points = []
    rows, columns, coefficients = [], [], []
    overlap_reports = {}

    def add(index, position, weight, normal, params, bath, nodes, values):
        rows.extend([len(points)]*len(nodes))
        columns.extend(nodes)
        coefficients.extend(values)
        points.append((index, position, weight, normal, params, bath))


    def patch(index, faces, kn_Pa_m, kt_Pa_m, mu, other=None, gap_m=0., preload_Pa=0.,
              bath_K=None, background_W_m2K=0., slope_W_KN=0., nonmatching=False,
              overlap_m2=None, interior_level=None, gap_film=None, seat_z_m=None):
        k, depth = 0., 1.
        if gap_film is not None:
            if not isinstance(gap_film, dict) or set(gap_film) != {"k_W_mK", "depth_m"}:
                raise ValueError("give gap_film k_W_mK and depth_m")
            k, depth = gap_film["k_W_mK"], gap_film["depth_m"]
            if any(type(v) not in (float, int) or not 0 < v < np.inf for v in (k, depth)):
                raise ValueError("give positive finite gap_film k_W_mK and depth_m")
        params = _array([kn_Pa_m, kt_Pa_m, mu, gap_m, preload_Pa, background_W_m2K,
                         slope_W_KN, k, depth], (9,), "patch properties")
        if not faces or min(params[:2]) <= 0 or min(params[2:]) < 0:
            raise ValueError("need faces, positive stiffness and nonnegative patch properties")
        if type(nonmatching) is not bool or (nonmatching and other is None):
            raise ValueError("nonmatching requires two opposing patches")
        if other is not None and not nonmatching and len(other) != len(faces):
            raise ValueError("provide one other triangle per face")
        if bath_K is not None and (other is not None or bath_K <= 0 or not coupled):
            raise ValueError("positive bath_K only for rigid thermal supports")
        if any(params[5:8]) and (not coupled or (other is None and bath_K is None)):
            raise ValueError("conductance needs thermal model and other or bath_K")
        if overlap_m2 is not None and not nonmatching:
            raise ValueError("overlap_m2 requires nonmatching faces")
        if interior_level is not None:
            if (other is not None and (partitions is None or nonmatching)) or type(interior_level) is not int or interior_level < 0:
                raise ValueError("interior_level needs a rigid patch and nonnegative integer")
            rule = _interior(interior_level)
        if seat_z_m is not None and (not nonmatching or type(seat_z_m) not in (int,float)
                                     or not np.isfinite(seat_z_m)):
            raise ValueError("seat_z_m requires a finite plane and nonmatching faces")
        if nonmatching:
            normal = exterior(faces[0])[1]
            for face in faces[1:] + other:
                exterior(face)
            # Unit h returns the geometric weights. Use the same jump for
            # displacement and temperature, and its transpose for loads.
            chart = x
            if seat_z_m is not None:
                # Small wear. Keep the bulk geometry, pair on the original plane.
                if (normal[2] <= 0 or np.min(x[np.unique(faces),2]) < seat_z_m
                        or np.max(x[np.unique(other),2]) > seat_z_m):
                    raise ValueError("seat_z_m must separate receded upper and lower faces")
                normal = np.array([0.,0.,1.])
                chart = x.copy()
                chart[np.unique(faces+other),2] = seat_z_m
            jump, weights, summary = assembly._interfaces(
                chart, cells, frame, [dict(a=faces, b=other, h_W_m2K=1., overlap_m2=overlap_m2)],
                allow_empty=True)[0]
            first = np.unique(faces)
            positions = jump[:, first] @ chart[first]
            if seat_z_m is not None:
                recession = jump @ (x[:,2]-chart[:,2])
            overlap_reports[str(index)] = summary
            for j, weight in enumerate(weights):
                region = slice(jump.indptr[j], jump.indptr[j+1])
                local = params
                if seat_z_m is not None:
                    local = params.copy()
                    local[3] += recession[j]
                add(index, positions[j], weight, normal, local, 0.,
                    jump.indices[region], jump.data[region])
            return
        mapping = {}
        for j, face in enumerate(faces):
            area, normal = exterior(face)
            partners = [None]*3
            if other is not None:
                partners = other[j]
                _, inward = exterior(partners)
                if (set(face).intersection(partners) or not np.array_equal(x[list(face)], x[list(partners)])
                        or np.linalg.norm(inward+normal) > 1e-10):
                    raise ValueError("pair distinct coincident vertices in order on opposing faces")
            for node, partner in zip(face, partners):
                if partner is not None and (mapping.setdefault(node, partner) != partner
                                            or mapping.setdefault(partner, node) != node):
                    raise ValueError("inconsistent vertex pairing")
            if interior_level is not None:
                pieces = [(np.eye(3), 1.)] if partitions is None else partitions[j]
                for vertices, fraction in pieces:
                    for shape in rule @ vertices:
                        nodes, values = list(face), shape
                        if other is not None:
                            nodes.extend(partners)
                            values = np.r_[shape, -shape]
                        add(index, shape @ x[list(face)], area*fraction/len(rule), normal, params,
                            bath_K or 0., nodes, values)
                continue
            for node, partner in zip(face, partners):
                nodes = [node] if partner is None else [node, partner]
                add(index, x[node], area/3, normal, params, bath_K or 0., nodes, [1., -1.][:len(nodes)])

    for i, data in enumerate(patches):
        patch(i, **data)
    if not points:
        return (np.empty(0, int), np.empty(0), np.empty((0, 3)), np.empty((9, 0)),
                np.empty(0), csr_matrix((0, len(x))), np.empty((0, 3)), overlap_reports)
    index, positions, area, normals, params, baths = map(np.array, zip(*points))
    G = coo_matrix((coefficients, (rows, columns)), shape=(len(points), len(x))).tocsr()
    return index, area, normals, params.T, baths, G, positions, overlap_reports


def _clipped_integrals(vertices, pressure):
    """Integrate positive part of signed affine pressure and its first moment."""
    polygon = []
    for i, value in enumerate(pressure):
        previous = pressure[i-1]
        if (value > 0) != (previous > 0):
            t = previous/(previous-value)
            polygon.append(((1-t)*vertices[i-1]+t*vertices[i], 0.))
        if value > 0:
            polygon.append((vertices[i], value))
    area, integral, first = 0., 0., np.zeros(3)
    for i in range(2, len(polygon)):
        x, p = map(np.asarray, zip(polygon[0], polygon[i-1], polygon[i]))
        a = np.linalg.norm(np.cross(x[1]-x[0], x[2]-x[0]))/2
        area += a
        integral += a*p.sum()/3
        # Integral of barycentric products is A/6 (diagonal), A/12 otherwise.
        first += a*(x.sum(axis=0)*p.sum()+p @ x)/12
    return area, integral, first


def _resultants(patches, index, positions, normals, area, nodal, signed, normal_weights=None):
    summaries = []
    start = 0
    for i, patch in enumerate(patches):
        stop = start + np.count_nonzero(index == i)
        region = slice(start, stop)
        closed, force, moment = 0., np.zeros(3), np.zeros(3)
        hidden_area = hidden_force = compression = 0.
        for j in range(start, stop, 3):
            vertices, pressure = positions[j:j+3], signed[j:j+3]
            if patch.get("nonmatching") or patch.get("interior_level") is not None:
                # Inverse of the degree-two three-point barycentric rule.
                vertices = 2*vertices - vertices.mean(axis=0)
                pressure = 2*pressure - pressure.mean()
            a, f, first = _clipped_integrals(vertices, pressure)
            if normal_weights is not None and np.max(signed[j:j+3]) <= 0:
                hidden_area += a
                hidden_force += f
            compression += f
            closed += a
            force += f*normals[j]
            moment += np.cross(first, normals[j])
        normal_load = (area[region]*np.maximum(0., signed[region]))[:, None]*normals[region]
        if normal_weights is not None:
            normal_load = normal_weights[region, None]*normals[region]
        summaries.append(dict(
            area_m2=float(area[region].sum()), closed_m2=float(closed),
            force_N=nodal[region].sum(axis=0).tolist(),
            moment_Nm=np.cross(positions[region], nodal[region]).sum(axis=0).tolist(),
            clipped_normal_N=force.tolist(), clipped_normal_moment_Nm=moment.tolist(),
            normal_error_N=(normal_load.sum(axis=0)-force).tolist(),
            normal_moment_error_Nm=(np.cross(positions[region], normal_load).sum(axis=0)-moment).tolist()))
        if normal_weights is not None:
            sampled = area[region] @ np.maximum(0., signed[region])
            summaries[-1].update(shear_cap_N=float(patch["mu"]*compression),
                                 sampled_shear_cap_N=float(patch["mu"]*sampled),
                                 unsampled_closed_m2=float(hidden_area),
                                 unsampled_compression_N=float(hidden_force),
                                 unsampled_shear_cap_N=float(patch["mu"]*hidden_force))
        start = stop
    return summaries


def _transfer(x, jump, forces, report):
    """Check the actual transpose loads on both sides in reference coordinates."""
    result = {}
    balance = np.zeros(3)
    couple = np.zeros(3)
    for side in ("a", "b"):
        nodes = report[side]["nodes"]
        loads = jump[:, nodes].T @ forces
        force = loads.sum(axis=0)
        moment = np.cross(x[nodes], loads).sum(axis=0)
        result[side] = dict(loads_N=loads.tolist(), force_N=force.tolist(), moment_Nm=moment.tolist())
        balance += force
        couple += moment
    return dict(**result, balance_N=balance.tolist(), balance_Nm=couple.tolist())


def _law(relative, anchors, normals, params):
    kn, kt, mu, gap, preload = params[:5]
    normal_motion = np.sum(normals*relative, axis=1)
    tangent = relative - normal_motion[:, None]*normals
    opening = gap + normal_motion - preload/kn
    p = np.maximum(0., -kn*opening)
    trial = kt[:, None]*(anchors-tangent)
    size = np.linalg.norm(trial, axis=1)
    limit = mu*p
    sliding = size > limit
    direction = trial/np.where(size > 0, size, 1.)[:, None]
    shear = np.minimum(size, limit)[:, None]*direction
    # Minus derivative of traction. Sliding changes both the radius of the
    # Coulomb disk and the direction of the returned shear.
    nn = normals[:, :, None]*normals[:, None, :]
    plane = np.eye(3)-nn
    jac = kn[:, None, None]*nn + kt[:, None, None]*plane
    s = sliding
    d = direction[s, :, None]
    jac[s] = (kn[s, None, None]*(nn[s] + mu[s, None, None]*d*normals[s, None, :])
              + (kt[s]*limit[s]/size[s])[:, None, None]*(plane[s]-d*direction[s, None, :]))
    jac[p == 0] = 0.
    state = np.where(p == 0, "open", np.where(sliding, "slip", "stick"))
    updated = np.where((sliding | (p == 0))[:, None], tangent+shear/kt[:, None], anchors)
    return p, shear, jac, state, updated, opening


def _front_normal(patches, index, area, signed):
    """Active surface mass for signed pressure and its displacement tangent."""
    from .contact_heat import _positive

    blocks = []
    inverse = 2*np.eye(3)-1/3
    mass = (np.eye(3)+1)/12
    for j in range(0, len(index), 3):
        patch = patches[index[j]]
        R = inverse if patch.get("nonmatching") or patch.get("interior_level") is not None else np.eye(3)
        pressure = R @ signed[j:j+3]
        block = np.zeros((3, 3))
        for tri in _positive(pressure):
            N = tri @ R
            block += abs(np.linalg.det(tri))*(N.T @ mass @ N)
        blocks.append(3*area[j]*block)
    ids = np.arange(len(index)).reshape(-1, 3)
    return _sparse.matrix(ids, np.asarray(blocks), len(index))


def _conductance(area, params, pressure, gap):
    """Parallel pressure, fixed and stagnant film paths at the current opening."""
    h = params[5]+params[6]*pressure
    if np.any(params[7]):
        h += params[7]/(params[8]+np.maximum(gap, 0.))
    return area*h


def _front_exchange(patches, index, area, signed, params):
    """P1 Robin mass in the existing three-sample trace coordinates."""
    from .contact_heat import _positive

    blocks = []
    inverse = 2*np.eye(3)-1/3
    mass = np.eye(3)+1
    for j in range(0, len(index), 3):
        patch = patches[index[j]]
        R = inverse if patch.get("nonmatching") or patch.get("interior_level") is not None else np.eye(3)
        pressure = R @ signed[j:j+3]
        block = params[5, j]*mass/12
        for tri in _positive(pressure):
            p = tri @ pressure
            # Integral of N_i N_j p on this subtriangle divided by its area.
            local = mass*(p.sum()+p[:, None]+p[None, :])/60
            block += params[6, j]*abs(np.linalg.det(tri))*(tri.T @ local @ tri)
        blocks.append(3*area[j]*(R.T @ block @ R))
    ids = np.arange(len(index)).reshape(-1, 3)
    return _sparse.matrix(ids, np.asarray(blocks), len(index)), np.asarray(blocks)


def _reservoirs(structure, x, baths):
    # Integrate the Robin law with the consistent P1 surface mass.
    reservoirs = []
    if baths:
        from collections import Counter
        boundary = Counter(tuple(sorted(f)) for tet in structure["tetrahedra"]
                           for f in combinations(tet, 3))
        for spec in baths:
            faces = spec["faces"]
            h, ambient = spec["conductance_W_m2K"], spec["temperature_K"]
            if (not faces or any(type(v) not in (int, float) or not 0 < v < np.inf
                                 for v in (h, ambient))):
                raise ValueError("give positive finite bath temperature and conductance")
            for face in faces:
                if any(type(i) is not int for i in face) or boundary.pop(tuple(sorted(face)), 0) != 1:
                    raise ValueError("use each exterior bath face once")
            a, b, c = x[faces].transpose(1, 0, 2)
            area = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
            blocks = h*area[:, None, None]*(1+np.eye(3))/12
            R = _sparse.matrix(np.asarray(faces), blocks, len(x))
            reservoirs.append((R, ambient))
    return reservoirs


def _thermal(structure, x, conductivity_W_mK, fixed_K, nodal_power_W, reference_K,
             times_s=None, initial_K=None, capacity_J_m3K=None, *, links=None, baths=(), bonds=(),
             conductivity_law=None, capacity_law=None, cavities=(), coolant_streams=()):
    k = _conductivity.field(conductivity_W_mK, len(structure["materials"]))
    _conductivity.positive(k)
    if not 0 < reference_K < np.inf or "delta_K" in structure:
        raise ValueError("need positive k, reference_K and no prescribed delta_K")
    if times_s is None and (initial_K is not None or capacity_J_m3K is not None or capacity_law is not None):
        raise ValueError("provide times_s with heat capacity and initial temperature")
    cells, ids = np.asarray(structure["tetrahedra"]), structure["material_ids"]
    law = None if conductivity_law is None else _conductivity.Law(cells, ids, k, **conductivity_law)
    H, operators, cap = assembly._conduction(x, cells, ids, k, times_s, capacity_J_m3K, law=law)
    capacity = None if capacity_law is None else _capacity.Law(
        x, cells, ids, capacity_J_m3K, **capacity_law)
    if links is not None and links.thermal:
        H = H+links.conduction(len(x))
    if links is not None and times_s is not None:
        cap += links.capacity
        if capacity:
            capacity.extra = links.capacity
    for jump, area, _, h, _ in bonds:
        H = H + jump.T @ diags(area*h) @ jump
    T, free = assembly._boundary(len(x), fixed_K)
    fixed_walls, moving, groups = [], {}, {}
    if cavities:
        exterior = assembly._patch_reader(x, cells)
        for i, wall in enumerate(cavities):
            spec = dict(wall, intervals=None if times_s is None else len(times_s)-1)
            if "group_sizes" in spec:
                counts = spec.pop("group_sizes")
                if (not isinstance(counts, list) or not counts
                        or any(type(n) is not int or n < 1 for n in counts)
                        or sum(counts) != len(spec["faces"])):
                    raise ValueError("partition cavity triangles with positive integer group_sizes")
                groups[i] = np.cumsum([0]+counts[:-1])
            geometry = spec.pop("geometry", "reference")
            if geometry == "deformed":
                exterior(spec["faces"])  # reserve triangles even across mixed configurations
                moving[i] = spec
                fixed_walls.append(None)
            elif geometry == "reference":
                fixed_walls.append(_radiation.cavity(x, exterior, structure["frame"], **spec))
            else:
                raise ValueError("choose reference or deformed cavity geometry")
    reservoirs = _reservoirs(structure, x, baths)
    for R, _ in reservoirs:
        H = H+R
    supply_W = sum((R @ np.full(len(x), t) for R, t in reservoirs), 0.)
    if coolant_streams:
        streams = _wall_coolant.prepare(x, cells, coolant_streams, None if times_s is None else len(times_s)-1)
    baseline = _array(nodal_power_W, T.shape, "nodal_power_W")

    initial = np.full(len(x), reference_K, float)
    if times_s is not None:
        initial = _array(initial_K, T.shape, "initial_K").copy()
        if np.any(initial <= 0) or np.any(initial[~free] != T[~free]) or np.any(cap <= 0):
            raise ValueError("check positive capacities, initial_K and fixed_K agreement")

        if law:
            law.check(initial)
        if capacity:
            capacity.check(initial)
            cap = capacity.at(initial)

    def balance(G, baths, conductance, extra, previous, dt, earlier=None, exchange=None,
                *, displacement=None, interval=0, fluid=None):
        base, load = H, supply_W
        if coolant_streams:
            base, load, channels = _wall_coolant.eliminate(
                streams, interval if dt is not None else 0, dt, fluid, H, supply_W)
        closed = fixed_walls.copy()
        geometry = {}
        if moving:
            # Freeze the latest equilibrium geometry only for this thermal Newton solve.
            moved = x + displacement.reshape(x.shape)
            exterior = assembly._patch_reader(moved, cells)
            for i, spec in moving.items():
                wall = _radiation.cavity(moved, exterior, structure["frame"], **spec)
                closed[i] = wall
                geometry[str(i)] = getattr(wall, "inner", wall).audit
        for wall in closed:
            wall.at(interval)
        q = baseline + extra
        prior_flow = 0. if earlier is None else earlier*(G @ previous-baths)
        A = base + G.T @ (diags(conductance) if exchange is None else exchange) @ G
        has_core = links is not None and links.cores
        core_supply = 0.
        if has_core and dt is not None:
            A, core_supply = links.core_operator(dt, A, core_supply)
        supply = conductance*baths if exchange is None else exchange @ baths
        storage = cap if dt is None else cap/dt
        temp = T.copy() if dt is None else previous.copy()
        iterations = 0
        if dt is None and (law or closed):
            temp[free] = reference_K
        if dt is None and law:
            law.initialize(temp, free)
        if free.any() and (law or capacity or closed):
            applied = q + load + core_supply + G.T @ (supply-prior_flow)
            iterations = _radiation.advance([], A, temp, free, applied, 0, storage,
                                             law=law, capacity=capacity, dt=dt, cavities=closed)
        elif free.any():
            direct = _sparse.factor(A[free][:, free] + diags(storage[free]), "check thermal paths to baths or fixed_K")
            temp[free] += direct((q + load + core_supply + G.T @ (supply-prior_flow) - A @ temp)[free])
        if not np.isfinite(temp).all() or np.any(temp <= 0):
            raise ValueError("check mesh, heat sources and temperature range")
        jump = G @ temp - baths
        flow = (conductance*jump if exchange is None else exchange @ jump) + prior_flow
        if capacity:
            capacity.check(temp)
            storage = capacity.at((temp+previous)/2)/dt
        rate = storage*(temp-previous)
        sink = q + load - base @ temp - G.T @ flow - rate
        core_rate = 0.
        if has_core:
            states = links.core_state(temp, dt)
            for state in states:
                trace = links.cores[state["tie"]][0]
                sink -= trace.T @ np.array([state["storage_W"]])
                core_rate += state["storage_W"]
        if law:
            law.check(temp)
            sink -= law.correction(temp, False) @ temp
        transfers = []
        for wall in closed:
            load, outward, _ = wall.evaluate(temp, False)
            sink -= load
            transfers.append(outward.tolist())
        rejection = flow[baths > 0].sum() + sink[~free].sum()
        external = {str(i): sum(transfers[i]) for i, w in enumerate(closed) if w.bath is not None}
        rejection += sum(external.values())
        if reservoirs:
            losses = [float((R @ (temp-t)).sum()) for R, t in reservoirs]
            rejection += sum(losses)
        total_input = q.sum()
        if coolant_streams:
            reports = [_wall_coolant.balance(temp, *stream) for stream in channels]
            core_rate += sum(report["storage_W"] for report in reports)
            rejection += sum(report["heat_out_W"] for report in reports)
            total_input += sum(report.get("source_W", 0.) for report in reports)
        net = rejection + rate.sum() + core_rate - total_input
        energy = {} if dt is None else dict(input_J=float(dt*total_input), rejected_J=float(dt*rejection),
                                            stored_J=float(dt*(rate.sum()+core_rate)), imbalance_J=float(-dt*net))
        if coolant_streams:
            energy["coolant_streams"] = reports
        if has_core:
            energy["tie_cores"] = states
        if closed:
            energy["cavity_out_W"] = transfers
        if external:
            energy["cavity_surroundings_W"] = external
            if any(spec.get("allow_dark_ports") for spec in cavities):
                energy["cavity_port_area_m2"] = {
                    str(i): getattr(w, "inner", w).audit["port_area_m2"]
                    for i, w in enumerate(closed) if w.bath is not None}
        if groups:
            energy["cavity_pairs_W"] = {str(i): closed[i].net_to(temp, starts).tolist()
                                         for i, starts in groups.items()}
        if moving:
            energy["deformed_cavities"] = geometry
        if law or capacity or closed:
            energy["thermal_newton_iterations"] = iterations
        if law or k.ndim > 1:
            flux = np.einsum("ijk,ik->ij", operators, temp[cells])
            if law:
                flux += law.flux_change(temp)
            energy["cell_flux_W_m2"] = flux.tolist()
        if reservoirs:
            energy["bath_out_W"] = losses
        return temp, dict(input_W=float(total_input), temperature_K=temp.tolist(), heat_out_W=flow.tolist(),
                          sink_W=np.where(free, 0., sink).tolist(), balance_W=float(net),
                          residual_W=float(np.max(np.abs(sink[free]), initial=0.)), **energy)
    return balance, initial, cap


def _expansion(structure, records, size):
    """Linear tetrahedra give a constant force operator on cell-mean temperatures."""
    cells = np.asarray(structure["tetrahedra"])
    strains = np.array([structure["alpha_laws"][i][0] for i in structure["material_ids"]])
    rows = np.concatenate([r[0] for r in records])
    values = np.concatenate([V * B.T @ D @ e for (_, B, D, _, V), e in zip(records, strains)])
    operator = coo_matrix((values, (rows, np.repeat(np.arange(len(records)), 12))),
                          shape=(size, len(records))).tocsr()

    def update(delta):
        mean = delta[cells].mean(axis=1)
        return operator @ mean, mean[:, None]*strains
    return update


def _linear_work(previous, law, anchors, area, params):
    """Integrate a collinear shear ramp with affine pressure between endpoints."""
    p0, s0, gap0 = previous
    p1, _, _, _, updated, gap1 = law
    if np.any(((gap0 > 0) & (gap1 < 0)) | ((gap0 < 0) & (gap1 > 0))):
        raise ValueError("linear slip_rule needs an explicit zero-gap step at contact changes")
    delta = anchors-updated
    distance = np.linalg.norm(delta, axis=1)
    # Include the final unloading stroke down to zero pressure.
    slip = np.where((p0 > 0) | (p1 > 0), distance, 0.)
    active = slip > 0
    direction = delta[active]/slip[active, None]
    projection = np.sum(direction*s0[active], axis=1)
    start = params[2, active]*p0[active]
    end = params[2, active]*p1[active]
    transverse = np.linalg.norm(s0[active]-direction*projection[:, None], axis=1)
    if np.any(transverse > 1e-10*np.maximum(start, end)):
        raise ValueError("linear slip_rule requires collinear sliding, use endpoint with refined steps")
    # Trial shear minus signed yield cap starts at -margin, ends at
    # stiffness times slip. Only the final fraction contributes heat.
    margin = np.maximum(0., start-projection)
    excess = params[1, active]*slip[active]
    fraction = excess/(margin+excess)
    work = np.zeros_like(slip)
    work[active] = area[active]*slip[active]*(end + .5*fraction*(start-end))
    duration = np.zeros_like(slip)
    duration[active] = fraction
    return slip, work, duration


def _rail_weights(area, params, pressure, ramp):
    """Integrals of conductance times earlier and later affine temperature hats."""
    if ramp is None:
        half = .5*area*(params[5]+params[6]*pressure)
        return half, half
    _, p0, p1, start, end = ramp
    # On the closed interval integrate a linear pressure times each
    # linear time hat exactly. Background conduction survives opening.
    duration = end-start
    scale = area*params[6]*duration/6
    half = .5*area*params[5]
    def weight(a, b):
        return half+scale*((2*a+b)*p0+(a+2*b)*p1)
    return weight(1-start, 1-end), weight(start, end)


def _rail_ramp(previous, law, anchors, area, params, normals, old, new):
    """Clip a fixed-node axial stroke at opening or re-entry, per sample."""
    p0, s0, g0 = previous
    g1 = law[5]
    leaving = (g0 < 0.) & (g1 > 0.)
    arriving = (g0 > 0.) & (g1 < 0.)
    crossing = leaving | arriving
    zero = np.divide(g0, g0-g1, out=np.zeros_like(g0), where=crossing)
    start = np.where(arriving, zero, 0.)
    end = np.where(leaving, zero, 1.)
    if crossing.any():
        relative = old+zero[:, None]*(new-old)
        tangent = relative-np.sum(relative*normals, axis=1)[:, None]*normals
        # Free travel before re-entry cannot preload the tangential spring.
        anchors = np.where(arriving[:, None], tangent, anchors)
        law = _law(new, anchors, normals, params)
        # Work stops at separation, while the committed anchor follows the
        # open surface all the way to the actual endpoint.
        updated = np.where(leaving[:, None], tangent, law[4])
        clipped = (*law[:4], updated, np.where(leaving, 0., g1))
    else:
        clipped = law
    initial = p0, s0, np.where(arriving, 0., g0)
    slip, work, duration = _linear_work(initial, clipped, anchors, area, params)
    return law, slip, work, (duration, p0, law[0], start, end)


def _chord_slip(previous, law, anchors, params):
    """Update shear and anchors for a prescribed constant-pressure straight stroke."""
    p0, s0 = previous
    p, shear, _, state, updated, _ = law
    if not np.allclose(p0, p, rtol=1e-12, atol=0.):
        raise ValueError("chord slip_rule requires constant pressure at each sample")
    slip = np.where(state == "slip", np.linalg.norm(updated-anchors, axis=1), 0.)
    cap = p*params[2]
    active = (state == "slip") & (cap > 0)
    if not active.any():
        return slip
    # Recover trial traction before projection, measured in units of the cap.
    scale = cap[active, None]
    radius = scale/params[1, active, None]
    start = s0[active]/scale
    motion = shear[active]/scale + (anchors[active]-updated[active])/radius - start
    length = np.linalg.norm(motion, axis=1, keepdims=True)
    direction = motion/np.where(length > 0, length, 1.)
    along = np.sum(direction*start, axis=1, keepdims=True)
    transverse = start - direction*along
    a = np.sqrt(np.maximum(0., 1.-np.sum(transverse**2, axis=1, keepdims=True)))
    # Exit of unit disk occurs after travel a-along. Integrate the
    # direction ODE over the remaining distance with scaled hyperbolics.
    x = np.maximum(0., length+along-a)
    decay = np.exp(-x)
    sinh = -.5*np.expm1(-2*x)
    cosh = 1.-sinh
    denom = cosh+a*sinh
    end = scale*((a*cosh+sinh)*direction + decay*transverse)/denom
    updated[active] += (end-shear[active])/params[1, active, None]
    shear[active] = end
    slip[active] = (radius*np.maximum(0., x+np.log1p((a-1)*sinh))).ravel()
    return slip


def _squared_margin(cap, vector):
    """Retain small radial differences in the represented input values."""
    from fractions import Fraction

    c = Fraction(float(cap))
    return float(c*c-sum(Fraction(float(v))**2 for v in vector))


def _reverse_turn(direction, change, cap, r):
    """Dimensionless slip and work close to antiparallel motion and r=1."""
    from scipy.integrate import quad
    from scipy.special import expit

    # 1-r can round to zero while contributing appreciably to work.
    bias = _squared_margin(cap, change)/cap**2/(1+r)
    unit = change/(r*cap)
    ratio = np.linalg.norm(direction+unit)/np.linalg.norm(direction-unit)
    if not ratio:
        return max(0., bias), .5*max(0., bias)

    # tanh passes through zero at x=turn. Split there and remove the
    # largest exponential factor on each interval before quadrature.
    turn = -np.log(ratio)/r

    def integrate(f, end):
        value, _, _, *failure = quad(f, 0., end, full_output=True, epsabs=1e-12, epsrel=1e-11)
        if failure:
            raise RuntimeError("reversal quadrature unresolved, refine contact steps")
        return value

    def moment(q):
        peak = min(q, 2*r)
        before = integrate(lambda x: np.exp((2*r-q)*x+(peak-2*r)*turn)
                           *expit(2*r*(turn-x)), turn)
        after = integrate(lambda x: np.exp(-q*x)*expit(2*r*x), np.inf)
        value = bias/q+2*r*(np.exp(-peak*turn)*before+np.exp(-q*turn)*after)
        if not value >= 0:
            raise RuntimeError("negative reversal moment, check contact precision")
        return value

    return moment(1), moment(2)


def _release_exit(shear, trial_change, cap):
    """Remaining chord fraction and yield direction for a positive starting cap."""
    # With time u scaled to reach separation at one, the elastic trial
    # divided by (1-u) follows a ray s + v*(s+b), v=u/(1-u).
    # Intersect with the initial disk, taking the *exit* on reversal.
    ray = shear + trial_change
    length = np.linalg.norm(ray)
    if not length:
        return 0., None
    axis = ray/length
    proj = shear @ axis
    margin = cap**2 - shear @ shear
    # For a nearly tangent ray an ulp of squared stress can move the
    # intersection by a finite fraction of the unloading interval.
    if abs(margin) <= np.sqrt(np.finfo(float).eps)*cap**2:
        margin = _squared_margin(cap, shear)
    margin = max(0., margin)
    root = np.sqrt(proj**2 + margin)
    travel = margin/(root+proj) if proj > 0 else root-proj
    remaining = length/(length+travel)
    direction = (shear+travel*axis)/cap

    return remaining, direction


def _release(shear, trial_change, cap, stiffness):
    """Slip (m) and loss (J/m²) through affine unloading to zero cap."""
    from scipy.integrate import quad

    if cap == 0:
        return float(np.linalg.norm(trial_change)/stiffness), 0.
    remaining, direction = _release_exit(shear, trial_change, cap)
    if direction is None:
        return 0., 0.
    # On the shrinking disk n=s/|s| turns towards b. In logarithmic
    # time x=-log((1-u)/remaining), c=n.b/|b| obeys c'=r*(1-c²).
    # The magnitude of plastic motion per unit u is (cap+|b|*c)/kt.
    r = np.linalg.norm(trial_change)/cap
    scale = remaining*cap/stiffness
    if not r:
        return scale, .5*scale*remaining*cap
    cosine = (direction @ trial_change)/(r*cap)
    if cosine < -.9 and .5 <= r < 2:
        slip, work = _reverse_turn(direction, trial_change, cap, r)
        return scale*slip, scale*remaining*cap*work
    if cosine >= 1 or cosine <= -1:
        slip = scale*max(0., 1+r*np.sign(cosine))
        return slip, .5*slip*remaining*cap
    offset = np.arctanh(cosine)

    def integral(order):
        if r >= 2:
            # Isolate the rapid rotation near x=0. Direct quadrature of
            # 1+r*tanh(offset+r*x) can miss the O(1/r) layer altogether.
            # Subtract the saturated rate analytically and use t=r*x.
            # At slip onset 1+r*cosine >= 0, so cosine >= -1/2 here.
            from scipy.special import expit

            def integrand(t):
                return 2*np.exp(-order*t/r)*expit(-2*(offset+t))
        else:
            def integrand(x):
                return np.exp(-order*x)*max(0., 1+r*np.tanh(offset+r*x))

        value, _, info, *failure = quad(
            integrand, 0., np.inf, full_output=True, epsabs=1e-12, epsrel=1e-11)
        if failure:
            raise RuntimeError("opening quadrature unresolved, refine contact steps")
        return (1+r)/order-value if r >= 2 else value

    return scale*integral(1), scale*remaining*cap*integral(2)


def _travel_law(old, residence, relative, anchors, normals, params, area, converged):
    """Clip affine relative motion to geometric entry and normal closure."""
    kn, kt, mu, gap, preload = params[:5]
    g0 = gap+(normals*old).sum(axis=1)-preload/kn
    g1 = gap+(normals*relative).sum(axis=1)-preload/kn
    closing = (g0 >= 0) & (g1 < 0)
    root = np.divide(g0, g0-g1, out=np.zeros_like(g0), where=closing)
    start = np.maximum(1-residence, root)
    reset = (residence < 1) | (g0 >= 0)
    delta = relative-old
    plane = np.eye(3)-normals[:, :, None]*normals[:, None, :]
    tangent = (plane @ delta[:, :, None])[:, :, 0]
    entry = old+start[:, None]*delta
    relaxed = (plane @ entry[:, :, None])[:, :, 0]
    anchor = np.where(reset[:, None], relaxed, anchors)
    p, shear, jac, state, updated, opening = _law(relative, anchor, normals, params)
    # Include motion of the relaxed anchor in the Newton tangent.
    slope = np.divide(root, g0-g1, out=np.zeros_like(root), where=closing & (root == start))
    derivative = start[:, None, None]*plane + (
        slope[:, None]*tangent)[:, :, None]*normals[:, None, :]
    jac -= jac @ derivative
    slip = np.where(state == "slip", np.linalg.norm(updated-anchor, axis=1), 0.)
    work = area*mu*p*slip
    # A relaxed spring loads collinearly from zero shear. Integrate the
    # affine Coulomb cap over just the yielding part of the stroke.
    initial = mu*kn*np.maximum(0., -(g0+start*(g1-g0)))
    moving = reset & (slip > 0)
    excess = kt[moving]*slip[moving]
    work[moving] += (.5*area[moving]*slip[moving]*(initial[moving]-mu[moving]*p[moving])
                     *excess/(initial[moving]+excess))
    if converged:
        for i in np.flatnonzero((g0 < 0) & (g1 >= 0)):
            duration = g0[i]/(g0[i]-g1[i])-start[i]
            if duration <= 0:
                continue
            s = kt[i]*(anchor[i]-relaxed[i])
            slip[i], loss = _release(s, -kt[i]*duration*tangent[i], initial[i], kt[i])
            work[i] = area[i]*loss
    return (p, shear, jac, state, updated, opening), slip, work


def _apply_wear(params, jump, depth_m):
    # Each node belongs to at most one contact side in a layer stack.
    depth = _array(depth_m, (jump.shape[1],), "wear_depth_m")
    if np.any(depth < 0):
        raise ValueError("give nonnegative wear_depth_m")
    gap = abs(jump) @ depth
    params[3] += gap
    return gap


def _departing(structure, patches, nodes_m, sample_m, overlap_m2, displacement_m,
               anchor_m, fraction, shift_m=None, sample_shift_m=None, spins=(), wear_depth_m=None):
    """Bind old face pairs once. Departed sites supply heat but no endpoint force."""
    shape = (len(structure["nodes_m"]), 3)
    old = _array(nodes_m, shape, "departure nodes_m")
    laws = [dict(p, overlap_m2=a) for p, a in zip(patches, overlap_m2, strict=True)]
    index, area, normals, params, _, G, points, _ = _interfaces(
        old, structure["tetrahedra"], laws, True, structure["frame"])
    if wear_depth_m is not None:
        _apply_wear(params, G, wear_depth_m)
    f = _array(fraction, (len(index),), "departure fraction")
    if points.tolist() != sample_m or np.any((f < 0) | (f > 1)):
        raise ValueError("departure needs matching samples and fractions in [0,1]")
    select = f < 1
    ids = index[select]
    jump = G[select]
    start = jump @ _array(displacement_m, shape, "departure displacement_m")
    anchors = _array(anchor_m, points.shape, "departure anchor_m")[select]
    if sample_shift_m is None:
        shift = _array(shift_m, (len(patches), 3), "departure shift_m")[ids]
    else:
        shift = _array(sample_shift_m, points.shape, "departure sample_shift_m")[select]
    if spins:
        rotation = _array(spins, (len(patches), 2, 2), "departure spins")[ids]
        for vector in (start, anchors):
            vector[:, :2] = np.einsum("ij,ijk->ik", vector[:, :2], rotation)

    def evaluate(u, share):
        end = start + f[select, None]*(jump @ u.reshape(shape) + shift - start)
        _, slip, work = _travel_law(start, np.ones(len(ids)), end, anchors,
                                    normals[select], params[:, select], area[select], True)
        upper, lower = jump.maximum(0).T, -jump.minimum(0).T
        energy = np.bincount(ids, weights=work, minlength=len(patches))
        heat = None
        if share is not None:
            split = np.asarray(share)[ids]
            heat = upper @ (work*split) + lower @ (work*(1-split))
        record = dict(previous_indices=np.flatnonzero(select).tolist(), slip_m=slip.tolist(),
                      slip_work_J=work.tolist(), upper_J=(upper @ work).tolist(),
                      lower_J=(lower @ work).tolist())
        return energy, heat, record

    return evaluate


def _substeps(previous, relative, anchors, normals, params, area, count):
    """Radial returns along a straight trace with endpoint displacement tangent."""
    nn = normals[:, :, None]*normals[:, None, :]
    plane = np.eye(3)-nn
    derivative = np.zeros_like(plane)
    slip = np.zeros(len(area))
    work = np.zeros(len(area))
    for j in range(1, count+1):
        t = j/count
        point = (1-t)*previous+t*relative
        pressure, shear, local, state, updated, gap = _law(point, anchors, normals, params)
        # local is minus d(traction)/d(point) at fixed anchor. A tangent
        # anchor shift enters with the opposite sign to point motion.
        jac = t*local-local @ plane @ derivative
        # New anchor = tangential point + shear/kt, even during stick.
        derivative = t*plane-(plane @ jac)/params[1, :, None, None]
        distance = np.where(state == "slip", np.linalg.norm(updated-anchors, axis=1), 0.)
        slip += distance
        work += area*params[2]*pressure*distance
        anchors = updated
    return (pressure, shear, jac, state, updated, gap), slip, work


def solve(structure, patches, steps, thermal=None, tolerance_N=1e-8, max_iterations=50,
          tolerance_K=1e-7, max_coupling=80, relaxation=0.5, friction_heat_to_faces=None,
          report_fill=False, slip_rule="endpoint", pair_limit_m=None, rail=None, checkpoint=None,
          slip_substeps=1, clip_heat=False, clip_normal=False, foundations=(), ties=(), joints=(), contact_state=None):
    """Ordered quasi-static platen translations and loads, steady or transient heat feedback."""
    return _advance(**locals())


def _bonded_stiffness(K, x, structure, joints, thermal):
    bonds = []
    for joint in joints:
        k, h = joint["stiffness_N_m3"], joint["conductance_W_m2K"]
        if (thermal is None or set(joint)-{"a", "b", "overlap_m2", "stiffness_N_m3", "conductance_W_m2K"}
                or any(type(q) not in (float, int) or not 0 < q < np.inf for q in (k, h))):
            raise ValueError("use thermal joints with positive stiffness and conductance")
        interface = dict(a=joint["a"], b=joint["b"], h_W_m2K=1.,
                         overlap_m2=joint.get("overlap_m2"))
        jump, weights, info = assembly._interfaces(
            x, structure["tetrahedra"], structure["frame"], [interface])[0]
        area_weights = np.asarray(weights)
        bonds.append((jump, area_weights, k, h, info))
        K = K + kron(jump.T @ diags(area_weights*k) @ jump, eye(3), format="csr")
    return K, bonds


def _bonded_fields(bonds, u, temperature):
    rows = []
    for jump, weights, k, h, info in bonds:
        delta = jump @ u.reshape(-1, 3)
        flux = h*weights @ (jump @ temperature)
        rows.append(dict(
            overlap=info, heat_a_to_b_W=float(flux),
            force_on_a_N=(-k*weights @ delta).tolist(),
            energy_J=float(.5*k*weights @ (delta**2).sum(axis=1))))
    return rows


def _advance(structure, patches, steps, thermal=None, tolerance_N=1e-8, max_iterations=50,
          tolerance_K=1e-7, max_coupling=80, relaxation=0.5, friction_heat_to_faces=None,
          report_fill=False, slip_rule="endpoint", pair_limit_m=None, rail=None, checkpoint=None,
          slip_substeps=1, clip_heat=False, clip_normal=False, foundations=(), ties=(), joints=(), contact_state=None,
          *, start=0, stop=None, restart=None, accept=None, partitions=None):
    """Ordered quasi-static platen translations and loads, steady or transient heat feedback."""
    if type(clip_normal) is not bool or (clip_normal and (rail is not None or slip_rule == "chord")):
        raise ValueError("clip_normal requires fixed material pairs without chord or rail")
    if type(clip_heat) is not bool or (clip_heat and (thermal is None or rail is not None)):
        raise ValueError("clip_heat needs thermal contact without a rail")
    quadratic = structure.get("order") == 2
    if quadratic:
        from . import _quadratic_contact as p2
        required = {"times_s", "initial_K", "capacity_J_m3K", "conductivity_W_mK", "reference_K"}
        if (not thermal or not required.issubset(thermal)
                or set(thermal)-required-{"fluxes", "baths", "generation_W_m3", "initial_mid_K"}):
            raise ValueError("P2 needs transient thermal properties and optional fluxes, baths or generation_W_m3")
        if (not patches or not steps or thermal["times_s"] is None
                or "delta_K" in structure or clip_normal or clip_heat or rail is not None
                or pair_limit_m is not None or ties or joints
                or checkpoint is not None
                or partitions is not None or any("windows" in s for s in steps)):
            raise ValueError("P2 needs transient thermal steps on fixed material pairs without extensions")
    elif not patches or not steps or structure.get("order", 1) != 1:
        raise ValueError("provide patches and steps on a first-order solid")
    if (any(type(v) is not int or v < 1 for v in [max_iterations, max_coupling])
            or not 0 < relaxation <= 1 or min(tolerance_K, tolerance_N) <= 0):
        raise ValueError("positive tolerances and iteration budgets, relaxation in (0,1] required")
    if slip_rule not in ("endpoint", "linear", "chord", "release"):
        raise ValueError("slip_rule must be endpoint, linear, chord or release")
    if type(slip_substeps) is not int or slip_substeps < 1:
        raise ValueError("slip_substeps requires a positive integer")
    if slip_substeps > 1 and (slip_rule != "endpoint" or rail is not None or checkpoint is not None):
        raise ValueError("slip_substeps requires endpoint with fixed pairs, no rail or checkpoint")
    if type(report_fill) is not bool:
        raise ValueError("report_fill requires a boolean")
    materials = [dict(m) for m in structure["materials"]]
    laws = [solid._expansion(m) for m in materials]
    if any(law is not None for _, law in laws):
        raise ValueError("surface contact needs temperature-independent expansion coefficients")
    structure = dict(structure, materials=materials, alpha_laws=laws)
    x, K, base, free, records, edges = solid._assemble(**structure)
    if foundations:
        springs = solid._foundation(x, np.asarray(structure["tetrahedra"]), edges,
                                    foundations, base.size)
        K = K+springs
    if ties:
        from ._axial_ties import Ties
        links = Ties(x, structure["tetrahedra"], ties, thermal is not None)
        if links.mass.any() and "gravity_m_s2" in structure:
            base += np.outer(links.mass, structure["gravity_m_s2"]).ravel()
        if links.cores and checkpoint is not None:
            raise ValueError("use field_store for a tie core restart")
    K, bonds = _bonded_stiffness(K, x, structure, joints, thermal)
    if len(free):
        _sparse.factor(K[free][:, free], "constrain each body even with all patches open")
    if quadratic:
        index, area, normals, params, baths, G, positions, reports, side_a, side_b = p2.interfaces(
            x, structure["tetrahedra"], edges, patches, structure["frame"])
    else:
        index, area, normals, params, baths, G, positions, reports = _interfaces(
            x, structure["tetrahedra"], patches, thermal is not None, structure["frame"], partitions)
    if any(p.get("overlap_m2") == 0 for p in patches) and (
            pair_limit_m is not None or clip_heat or clip_normal or slip_rule != "endpoint"):
        raise ValueError("zero overlap requires endpoint contact without clipping or pair audit")
    if np.any(params[7]) and (clip_heat or rail is not None):
        raise ValueError("gap_film requires endpoint heat with fixed pairs")
    trace_x = np.vstack((x, x[np.asarray(edges)].mean(axis=1))) if quadratic and reports else x
    B = kron(G, eye(3), format="csr")
    ids = np.arange(B.shape[0]).reshape(-1, 3)
    if clip_normal:
        normal_trace = coo_matrix((normals.ravel(), (np.repeat(np.arange(len(area)), 3),
                                                     ids.ravel())), shape=(len(area), B.shape[0])).tocsr()
    if slip_rule == "chord" and B[:, free].nnz:
        raise ValueError("chord slip_rule requires fixed contact nodes")
    affine_heat = False
    if rail is not None:
        if rail.get("heat_rule", "endpoint") not in ("endpoint", "affine"):
            raise ValueError("rail heat_rule must be endpoint or affine")
        affine_heat = rail.get("heat_rule") == "affine"
        if affine_heat and (slip_rule != "linear" or thermal is None or thermal.get("times_s") is None):
            raise ValueError("affine rail heat_rule needs linear slip and transient heat")
        if slip_rule == "release":
            raise ValueError("release requires fixed material pairs without rail")
        from ._rail import Rail
        if (len(patches) != 1 or patches[0].get("other") is not None or B[:, free].nnz
                or np.any(params[4] <= params[0]*params[3])):
            raise ValueError("rail requires one preloaded rigid patch with fixed contact nodes")
        rail = Rail(positions, normals, rail["direction"], rail["origin_m"], rail["nodes_m"],
                    rail.get("thermal"))
    anchors = np.zeros_like(normals)
    u = np.zeros_like(base)
    history = []
    timing = {}
    if thermal is not None:
        if thermal.get("cavities"):
            covered = {tuple(sorted(face)) for p in patches for key in ("faces", "other")
                       for face in (p.get(key) or [])}
            covered.update(tuple(sorted(face)) for j in joints for key in ("a", "b")
                           for face in j[key])
            if any(tuple(sorted(face)) in covered
                   for spec in thermal["cavities"] for face in spec["faces"]):
                raise ValueError("keep cavity walls separate from contact and joint faces")
        if quadratic:
            balance, temperature, cap = p2.thermal(structure, x, **thermal)
        else:
            balance, temperature, cap = _thermal(structure, x, bonds=bonds, links=links if ties else None, **thermal)
        if thermal.get("times_s") is not None:
            times = _array(thermal["times_s"], (len(steps)+1,), "times_s")
            if times[0] != 0 or np.any(np.diff(times) <= 0):
                raise ValueError("times_s must increase from zero with one interval per step")
            timing = dict(times_s=times.tolist(), initial_K=temperature.tolist(), capacity_J_K=cap.tolist())
        if quadratic:
            timing.update(mid_edges=np.asarray(edges).tolist())
        expansion = (p2.expansion if quadratic else _expansion)(structure, records, base.size)
        reference = thermal["reference_K"]

    if pair_limit_m is not None:
        if (not isinstance(pair_limit_m, list) or
                any(type(v) not in (float, int) for v in pair_limit_m)):
            raise ValueError("pair_limit_m needs a list of distances per patch")
        limits = _array(pair_limit_m, (len(patches),), "pair_limit_m")
        if np.any(limits <= 0):
            raise ValueError("pair_limit_m needs one positive distance per patch")
        first = np.full(len(area), -1)
        at_risk = np.zeros(len(patches))
        if clip_normal:
            first_corner = np.full(len(area), -1)
    travel = departing = None
    cumulative = np.zeros(len(patches))
    wear_gap = None
    if contact_state is not None:
        from ._remap import restore
        if checkpoint is not None or rail is not None or slip_rule != "endpoint" or slip_substeps != 1:
            raise ValueError("use endpoint fixed pairs for contact_state")
        if contact_state.get("ordered") is True:
            depth = contact_state.get("wear_depth_m")
            if depth is not None:
                if any(p.get("seat_z_m") is not None for p in patches):
                    raise ValueError("do not add wear_depth_m to receded seats")
                if quadratic or len(steps) != 1 or not all(p.get("nonmatching") for p in patches):
                    raise ValueError("wear requires one P1 step on nonmatching faces")
                wear_gap = _apply_wear(params, G, depth)
            if "previous_jump_m" in contact_state or "residence_fraction" in contact_state:
                old = _array(contact_state.get("previous_jump_m"), (len(area), 3), "previous_jump_m")
                residence = _array(contact_state.get("residence_fraction"), (len(area),), "residence_fraction")
                if len(steps) != 1 or np.any((residence < 0) | (residence > 1)):
                    raise ValueError("travel needs one step and residence fractions in [0,1]")
                travel = old, residence
            if "departure" in contact_state:
                if quadratic or len(steps) != 1 or not all(p.get("nonmatching") for p in patches):
                    raise ValueError("departure requires one P1 step on nonmatching faces")
                departing = _departing(structure, patches, wear_depth_m=depth, **contact_state["departure"])
            # Exact quadrature binding also admits seats with no current area.
            if (contact_state["frame"] != structure["frame"]
                    or contact_state["sample_m"] != positions.tolist()
                    or contact_state["normal"] != normals.tolist()
                    or contact_state["patch_index"] != index.tolist()):
                raise ValueError("ordered contact samples changed")
            anchors = _array(contact_state["anchor_m"], (len(area), 3), "anchor_m") if len(area) else anchors
            cumulative = _array(contact_state["cumulative_J"], (len(patches),), "cumulative_J").copy()
            if np.any(cumulative < 0) or np.any(abs((anchors*normals).sum(axis=1)) > 1e-12):
                raise ValueError("give tangent anchors and nonnegative cumulative work")
        else:
            anchors, cumulative, timing["contact_transfer"] = restore(
                contact_state, structure["frame"], positions, index, normals, area)
    if checkpoint is not None:
        from .contact_history import _checkpoint
        if thermal and any("capacity_J_K" in seg for stream in thermal.get("coolant_streams", [])
                           for seg in stream["segments"]):
            raise ValueError("use field_store for a coolant storage restart")
        if (len(patches) != 1 or patches[0].get("interior_level") is None
                or slip_rule != "endpoint" or rail is not None or pair_limit_m is not None
                or (thermal is not None and not timing)):
            raise ValueError("checkpoint requires one interior rigid patch, endpoint steps, "
                             "no rail or pair audit, and transient heat if coupled")
        saved, anchors, u, cumulative = _checkpoint(
            frame=structure["frame"], positions=positions, normals=normals, area=area,
            params=params, nodes=x, temperature=temperature if timing else None, **checkpoint)
        if np.any(u[list(structure["fixed"])]):
            raise ValueError("saved displacement violates fixed constraints")
    if friction_heat_to_faces is not None:
        share = _array(friction_heat_to_faces, (len(patches),), "friction_heat_to_faces")
        if not timing or np.any((share < 0) | (share > 1)):
            raise ValueError("friction_heat_to_faces needs transient times_s and fractions in [0,1]")
        share = share[index]
        # G = first trace minus second trace. Rigid partners have no thermal DOFs.
        if quadratic:
            # Signed P2 shape values cannot identify the side of the interface.
            deposit = side_a.T @ diags(share) + side_b.T @ diags(1-share)
        else:
            deposit = G.maximum(0).T @ diags(share) - G.minimum(0).T @ diags(1-share)
        external = (1-share)*np.array([p.get("other") is None for p in patches])[index]

    fixed = set(structure["fixed"])
    if restart is not None:
        # Fixed material pairs. Continue at the original absolute step and
        # clock so path-dependent slip and thermal increments stay intact.
        u = np.asarray(restart["structure"]["displacement_m"]).ravel()
        anchors = np.asarray(restart["anchor_m"])
        pressure = np.asarray(restart["pressure_Pa"])
        shear = np.asarray(restart["shear_Pa"])
        opening = np.asarray(restart["effective_gap_m"])
        cumulative = np.array([r["cumulative_slip_work_J"] for r in restart["resultants"]])
        temperature = np.asarray(restart["temperature_K"])
        if quadratic:
            u = np.r_[u, np.asarray(restart["structure"]["mid_displacement_m"]).ravel()]
            temperature = np.r_[temperature, restart["mid_temperature_K"]]
        if ties and links.cores:
            links.commit(restart["tie_cores"])
        if slip_substeps > 1:
            last_relative = np.asarray(restart["relative_m"])
        if pair_limit_m is not None:
            first = np.asarray(restart["pair_first_exceeded"])
            at_risk = np.array([r["pair_audit"]["cumulative_flagged_slip_work_J"]
                                for r in restart["resultants"]])
            if clip_normal:
                first_corner = np.asarray(restart["pair_corner_first_exceeded"])
    fluid = restart.get("coolant_streams") if restart else None
    for step_id in range(start, len(steps) if stop is None else stop):
        step = steps[step_id]
        if set(step)-{"loads_N", "support_m", "rotation_rad", "extra_power_W", "prescribed_m", "shortening_m", "windows", "solid_stops"}:
            raise ValueError("step allows loads_N, support_m, rotation_rad, prescribed_m, shortening_m, windows, solid_stops and extra_power_W")
        if "solid_stops" in step:
            if not quadratic:
                raise ValueError("coupled solid_stops require P2 heat and displacement")
            trace_stops = p2.stop_load(structure, x, edges, step["solid_stops"])
        if ties:
            links.set_shortening(step.get("shortening_m", [0.]*len(ties)))
        elif "shortening_m" in step:
            raise ValueError("shortening_m needs ties")
        if "prescribed_m" in step and (rail is not None or checkpoint is not None):
            raise ValueError("prescribed_m incompatible with rail or checkpoint")
        if "windows" in step:
            sweep_start = x+u.reshape(x.shape)
        u[list(fixed)] = 0.
        seen = set()
        for dof, value in step.get("prescribed_m", ()):
            if (type(dof) is not int or dof not in fixed or dof in seen
                    or type(value) not in (int, float) or not np.isfinite(value)):
                raise ValueError("prescribed_m requires unique fixed DOFs and finite metres")
            u[dof] = value
            seen.add(dof)
        if quadratic:
            mid = u.reshape(-1,3)[len(x):]
            mask = np.ones(len(u), bool)
            mask[free] = False
            constrained = mask.reshape(-1,3)[len(x):]
            mid[constrained] = u.reshape(-1,3)[np.asarray(edges)].mean(axis=1)[constrained]
        if "windows" in step:
            from collections import Counter
            from itertools import combinations
            from .cad import swept_window, window
            if thermal is None or not isinstance(step["windows"], dict) or not step["windows"]:
                raise ValueError("windows need named receivers and thermal inputs")
            boundary = Counter(tuple(sorted(f)) for tet in structure["tetrahedra"]
                               for f in combinations(tet, 3))
            opaque = [f for f, count in boundary.items() if count == 1]
            for spec in step["windows"].values():
                if "sweep_intervals" in spec and not timing:
                    raise ValueError("sweep_intervals requires transient heat")
                if (set(spec)-{"sweep_intervals"} != {"faces","irradiance_W_m2","lower_m","upper_m","ray_direction"}
                        or spec["ray_direction"] is None
                        or type(spec["irradiance_W_m2"]) not in (int, float)
                        or not 0 <= spec["irradiance_W_m2"] < np.inf):
                    raise ValueError("provide directed windows with nonnegative finite irradiance_W_m2")
                keys = [tuple(sorted(f)) for f in spec["faces"]]
                if len(set(keys)) != len(keys) or any(boundary[f] != 1 for f in keys):
                    raise ValueError("window needs distinct exterior triangles")
        if "extra_power_W" in step and thermal is None:
            raise ValueError("extra_power_W requires thermal")
        extra = _array(step.get("extra_power_W", np.zeros(len(x))), (len(x),), "extra_power_W")
        if quadratic:
            extra = np.pad(extra, (0, len(edges)))
        shifts = _array(step.get("support_m", np.zeros((len(patches), 3))),
                        (len(patches), 3), "support_m")
        rotation = _array(step.get("rotation_rad", np.zeros_like(shifts)), shifts.shape, "rotation_rad")
        if any(p.get("other") is not None and (np.any(shifts[i]) or np.any(rotation[i]))
               for i, p in enumerate(patches)):
            raise ValueError("prescribe motion only on rigid supports")
        motion = shifts[index] + np.cross(rotation[index], positions)
        loads = _array(step.get("loads_N", np.zeros_like(x)), x.shape, "loads_N")
        if thermal is not None:
            previous = temperature.copy()
            dt = times[step_id+1]-times[step_id] if timing else None
        ramp = None
        trace = []
        heat = {}
        iterations = []
        fill = []
        for _ in range(max_coupling):
            force = base.copy()
            force[:loads.size] += loads.ravel()
            if thermal is not None:
                thermal_force, strain = expansion(temperature-reference)
                force += thermal_force
                if ties:
                    links.expand(temperature, reference, dt)

            def evaluate(v):
                relative = (B @ v).reshape(-1, 3)-motion
                if travel is not None:
                    law, distance, energy = _travel_law(
                        *travel, relative, anchors, normals, params, area, False)
                elif step_id and slip_substeps > 1:
                    law, distance, energy = _substeps(
                        last_relative, relative, anchors, normals, params, area, slip_substeps)
                else:
                    law = _law(relative, anchors, normals, params)
                    distance = energy = None
                active = normal_weights = None
                if clip_normal:
                    signed = -params[0]*law[5]
                    active = _front_normal(patches, index, area, signed)
                    normal_weights = active @ signed
                    nodal = normal_weights[:, None]*normals + area[:, None]*law[1]
                else:
                    nodal = area[:, None]*(law[0][:, None]*normals + law[1])
                residual = K @ v - force - B.T @ nodal.ravel()
                if ties:
                    residual += links.B.T @ links.force(v) + links.radial(v)
                error = float(np.max(abs(residual[free]), initial=0.))
                return error, residual, law, nodal, distance, energy, active, normal_weights

            failure = f"contact equilibrium unresolved at step {step_id}, refine steps and check stiffness"
            for iteration in range(max_iterations+1):
                error, reaction, law, nodal, slip, work, active, normal_weights = evaluate(u)
                if error <= tolerance_N:
                    break
                if iteration == max_iterations:
                    raise RuntimeError(failure)
                tangent = _sparse.matrix(ids, area[:, None, None]*law[2], B.shape[0])
                if clip_normal:
                    # Moving boundary contributes zero because pressure vanishes
                    # there. Replace only the sampled normal-normal derivative.
                    correction = (active-diags(area*(law[0] > 0))) @ diags(params[0])
                    tangent += normal_trace.T @ correction @ normal_trace
                J = K + B.T @ tangent @ B
                if ties:
                    J += links.tangent(u)
                    for guide in links.guides.values():
                        J += guide.tangent(u)
                try:
                    tangent = J[free][:, free].tocsc()
                    factor = splu(tangent)
                    increment = factor.solve(-reaction[free])
                    if report_fill:
                        # Explicit factors exclude unused slots in internal SuperLU storage.
                        fill.append(dict(tangent_nnz=int(tangent.nnz), lower_nnz=int(factor.L.nnz),
                                         upper_nnz=int(factor.U.nnz)))
                    del factor, tangent
                except RuntimeError as exc:
                    raise RuntimeError(failure) from exc
                for backtrack in range(24):
                    trial = u.copy()
                    trial[free] += 0.5**backtrack*increment
                    if evaluate(trial)[0] < error:
                        u = trial
                        break
                else:
                    raise RuntimeError(failure)
            iterations.append(iteration)
            # Measure slip from the last committed state, never from an
            # intermediate coupling iterate. An open anchor reset does no work.
            if travel is not None:
                law, slip, work = _travel_law(
                    *travel, (B @ u).reshape(-1, 3)-motion, anchors, normals, params, area, True)
            elif step_id and slip_rule == "chord":
                # Only fixed reactions change. No free row depends on the corrected traction.
                slip = _chord_slip((pressure, shear), law, anchors, params)
                work = area*params[2]*law[0]*slip
                nodal = area[:, None]*(law[0][:, None]*normals + law[1])
                reaction = K @ u - force - B.T @ nodal.ravel()
                if ties:
                    reaction += links.B.T @ links.force(u) + links.radial(u)
            elif step_id and slip_rule == "linear" and rail is not None:
                # Rail contact nodes are constrained. Only reactions change.
                law, slip, work, ramp = _rail_ramp(
                    (pressure, shear, opening), law, anchors, area, params, normals,
                    last_relative, (B @ u).reshape(-1, 3)-motion)
                nodal = area[:, None]*(law[0][:, None]*normals + law[1])
                reaction = K @ u - force - B.T @ nodal.ravel()
                if ties:
                    reaction += links.B.T @ links.force(u) + links.radial(u)
            elif step_id and slip_rule == "linear":
                slip, work, _ = _linear_work((pressure, shear, opening), law, anchors, area, params)
            elif slip is None:
                slip = np.where(law[3] == "slip", np.linalg.norm(law[4]-anchors, axis=1), 0.)
                work = area*params[2]*law[0]*slip
                if (step_id or restart is not None) and slip_rule == "release":
                    for j in np.flatnonzero((pressure > 0) & (law[0] == 0)):
                        fraction = -opening[j]/(law[5][j]-opening[j])
                        kt = params[1, j]
                        # At an open endpoint the new anchor is the tangent
                        # itself. Discard all motion after separation.
                        change = fraction*(kt*(anchors[j]-law[4][j])-shear[j])
                        slip[j], loss = _release(shear[j], change, params[2, j]*pressure[j], kt)
                        work[j] = area[j]*loss
            if departing is not None:
                lost, lost_heat, departure = departing(u, friction_heat_to_faces)
            if thermal is None:
                break
            source = extra
            if friction_heat_to_faces is not None:
                friction = deposit @ (work/dt)
                if departing is not None:
                    friction += lost_heat/dt
                source = extra + friction
            if "solid_stops" in step:
                incident, stops = trace_stops(u)
                source = source + incident
            if "windows" in step:
                illuminated = {}
                moved = x + u.reshape(x.shape)
                for name, spec in step["windows"].items():
                    args = dict(spec)
                    density = args.pop("irradiance_W_m2")
                    if "sweep_intervals" in args:
                        row = swept_window(sweep_start, moved, opaque_faces=opaque, **args)
                    else:
                        row = window(moved, opaque_faces=opaque, allow_dark=True, **args)
                    watts = density*np.asarray(row["nodal_projected_area_m2"])
                    source = source + watts
                    illuminated[name] = dict(row, power_W=float(watts.sum()), nodal_power_W=watts.tolist())
            conductance = _conductance(area, params, law[0], law[5])
            if clip_heat:
                exchange, blocks = _front_exchange(patches, index, area, -params[0]*law[5], params)
                conductance = np.asarray(exchange.sum(axis=1)).ravel()
                target, heat = balance(G, baths, conductance, source, previous, dt, exchange=exchange,
                                       displacement=u, interval=step_id, fluid=fluid)
                heat.update(exchange_blocks_W_K=blocks.tolist(),
                            exchange_nodal_W=(G.T @ heat["heat_out_W"]).tolist())
            elif affine_heat:
                earlier, later = _rail_weights(area, params, law[0], ramp)
                target, heat = balance(G, baths, later, source, previous, dt, earlier,
                                       displacement=u, interval=step_id, fluid=fluid)
                heat.update(endpoint_conductance_W_K=conductance.tolist(),
                            earlier_W_K=earlier.tolist(), later_W_K=later.tolist())
                conductance = earlier+later
            else:
                target, heat = balance(G, baths, conductance, source, previous, dt,
                                       displacement=u, interval=step_id, fluid=fluid)
            if friction_heat_to_faces is not None:
                heat.update(friction_nodal_W=friction.tolist(), friction_external_W=float(external @ work/dt))
            if "windows" in step:
                heat["windows"] = illuminated
            if "solid_stops" in step:
                heat["solid_stops"] = stops
            mismatch = float(np.max(abs(target-temperature)))
            trace.append(mismatch)
            if mismatch <= tolerance_K:
                if timing:
                    temperature = target
                    fluid = heat.get("coolant_streams")
                    heat["time_s"] = float(times[step_id+1])
                heat.update(conductance_W_K=conductance.tolist(), mismatch_K=trace)
                break
            temperature += relaxation*(target-temperature)
        else:
            raise RuntimeError(f"thermal contact unresolved at step {step_id}, check relaxation or paths")
        if slip_substeps > 1 or (rail is not None and slip_rule == "linear"):
            last_relative = (B @ u).reshape(-1, 3)-motion
        pressure, shear, _, state, anchors, opening = law
        final = records if thermal is None else [
            (ids, B, D, e, V) for (ids, B, D, _, V), e in zip(records, strain)]
        fields = solid._fields(structure["frame"], x, K, free, final, u, reaction, edges)
        if quadratic:
            fields["stress_location"] = "cell_average"
        if foundations:
            fields["foundation_loads_N"] = (-(springs @ u)).reshape(-1, 3).tolist()
            fields["foundation_energy_J"] = float(.5*u @ (springs @ u))
        if ties:
            fields["ties"] = links.report(u, heat.get("temperature_K"))
            if links.cores:
                links.commit(heat["tie_cores"])
                for core in heat["tie_cores"]:
                    entry = fields["ties"][core["tie"]]
                    flow = entry["heat_a_to_b_W"]
                    half = core["storage_W"]/2
                    entry.update(core_K=core["core_K"], a_to_core_W=flow+half, core_to_b_W=flow-half)
        if bonds:
            fields["joints"] = _bonded_fields(bonds, u, heat["temperature_K"])
        if quadratic:
            totals = p2.resultants(len(patches), index, positions, area, nodal, pressure)
        else:
            totals = _resultants(patches, index, positions, normals, area, nodal, -params[0]*opening, normal_weights)
        elastic = area*np.sum(shear**2, axis=1)/(2*params[1])
        increments = np.bincount(index, weights=work, minlength=len(patches))
        if departing is not None:
            increments = increments + lost
            heat["departure"] = departure
            for total, loss in zip(totals, lost):
                total["exit_work_J"] = float(loss)
        cumulative += increments
        relative_m = (B @ u).reshape(-1, 3)-motion
        for i, total in enumerate(totals):
            select = index == i
            total["mean_relative_m"] = np.average(relative_m[select], axis=0,
                                                   weights=area[select]).tolist() if select.any() else None
            if str(i) in reports:
                total["transfer"] = _transfer(trace_x, G[select], nodal[select], reports[str(i)])
            total.update(shear_elastic_J=float(elastic[index == i].sum()),
                         slip_work_J=float(increments[i]), cumulative_slip_work_J=float(cumulative[i]))
        history.append(dict(slip_m=slip.tolist(), slip_work_J=work.tolist(), structure=fields,
                            resultants=totals, pressure_Pa=pressure.tolist(), shear_Pa=shear.tolist(),
                            force_N=nodal.tolist(), state=state.tolist(), anchor_m=anchors.tolist(),
                            effective_gap_m=opening.tolist(), iterations=iterations, **heat))
        if wear_gap is not None:
            history[-1]["wear_gap_m"] = wear_gap.tolist()
        if rail is not None:
            # Anchors belong to fixed material samples, independent of which
            # moving segment now receives the reaction and irreversible work.
            transfer = rail.advance(shifts[0], rotation[0], nodal, slip, work, ramp,
                                    dt if timing else None,
                                    external[0] if friction_heat_to_faces is not None else None)
            if friction_heat_to_faces is not None:
                transfer["external_W"] = (external[0]*np.array(transfer["slip_work_J"])/dt).tolist()
            history[-1]["rail"] = transfer
        if pair_limit_m is not None:
            # Track the material points, including motion while open. An anchor
            # reset or reversal cannot undo a past excursion from these pairs.
            relative = (B @ u).reshape(-1, 3)-motion
            tangent = relative - np.sum(relative*normals, axis=1)[:, None]*normals
            distance = np.linalg.norm(tangent, axis=1)
            first[(first < 0) & (distance > limits[index])] = step_id
            flagged = first >= 0
            at_risk += np.bincount(index, weights=work*flagged)
            history[-1].update(pair_offset_m=tangent.tolist(), pair_first_exceeded=first.tolist())
            for i, total in enumerate(totals):
                group = index == i
                seen = flagged & group
                total["pair_audit"] = dict(
                    limit_m=float(limits[i]), max_offset_m=float(distance[group].max()),
                    exceeded=bool(seen.any()), flagged_m2=float(area[seen].sum()),
                    flagged_closed_m2=float(area[seen & (pressure > 0)].sum()),
                    cumulative_flagged_slip_work_J=float(at_risk[i]))
                if clip_normal:
                    # The norm of an affine vector attains a maximum at
                    # a vertex. Reconstruct before taking any norms.
                    offsets = tangent[group].reshape(-1, 3, 3)
                    patch = patches[i]
                    if patch.get("interior_level") is not None or patch.get("nonmatching"):
                        offsets = 2*offsets-offsets.mean(axis=1, keepdims=True)
                    norms = np.linalg.norm(offsets, axis=2).ravel()
                    old = first_corner[group]
                    old[(old < 0) & (norms > limits[i])] = step_id
                    first_corner[group] = old
                    audit = total["pair_audit"]
                    audit.update(sample_exceeded=audit["exceeded"],
                                 corner_max_offset_m=float(norms.max()),
                                 exceeded=bool(audit["exceeded"] or (old >= 0).any()))
            if clip_normal:
                history[-1]["pair_corner_first_exceeded"] = first_corner.tolist()
        if clip_normal:
            history[-1].update(normal_weights_N=normal_weights.tolist(),
                               normal_elastic_J=float(-.5*(normal_weights @ opening)))
        if report_fill:
            history[-1]["newton_fill"] = fill
        if accept is not None:
            accepted = history.pop()
            if slip_substeps > 1:
                accepted["relative_m"] = last_relative.tolist()
            accept(step_id, accepted)
    if checkpoint is not None:
        saved.update(local_anchor_m=(anchors @ np.asarray(saved["axes"]).T).tolist(),
                     displacement_m=u.reshape(-1, 3).tolist(),
                     cumulative_slip_work_J=cumulative.tolist(),
                     temperature_K=temperature.tolist() if timing else None)
        timing["checkpoint"] = saved
    return dict(frame=structure["frame"], patch_index=index.tolist(), weight_m2=area.tolist(),
                normal=normals.tolist(), history=history, sample_m=positions.tolist(), overlap=reports, **timing)
