"""Direct P2 conduction and flat or cylindrical thermal contact on affine tetrahedra."""
from collections import Counter
from itertools import chain, combinations, pairwise
from math import factorial, prod

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def _moments(n, *, triple=False):
    # Each shape function is a sum of barycentric monomials.
    basis = [[(2, (i, i)), (-1, (i,))] for i in range(n)]
    basis.extend([[(4, edge)] for edge in combinations(range(n), 2)])

    def mean(indices):
        return (factorial(n-1)*prod(factorial(m) for m in Counter(indices).values())
                / factorial(n-1+len(indices)))

    if triple:
        return np.array([[[sum(a*b*c*mean(i+j+k) for a,i in p for b,j in q for c,k in r)
                           for r in basis] for q in basis] for p in basis])
    mass = np.array([[sum(a*b*mean(i+j) for a, i in p for b, j in q)
                      for q in basis] for p in basis])
    mixed = np.array([[sum(a*mean(i+(k,)) for a, i in p)
                       for k in range(n)] for p in basis])
    return mass, mixed


def _cylinder(a, b, spec, tolerance, full):
    """Develop two cylindrical boundary triangulations onto one metric chart."""
    if not isinstance(spec, dict) or set(spec) != {"origin_m", "axis", "radial", "radius_m"}:
        raise ValueError("cylinder requires origin_m, axis, radial and radius_m")
    from . import overlap
    origin, axis, radial = (np.asarray(spec[k], float) for k in ("origin_m", "axis", "radial"))
    radius = spec["radius_m"]
    if (any(v.shape != (3,) or not np.isfinite(v).all() for v in (origin, axis, radial))
            or type(radius) not in (int, float) or not 0 < radius < np.inf
            or max(abs(axis @ axis-1), abs(radial @ radial-1), abs(axis @ radial)) > 1e-12):
        raise ValueError("give positive radius_m, orthonormal axis and radial directions")
    error = 0.
    period = np.array([2*np.pi*radius, 0.])
    charts = []
    for mesh in (a, b):
        x = mesh["nodes_m"] - origin
        u, v = x @ radial, x @ np.cross(axis, radial)
        error = max(error, float(np.max(abs(np.hypot(u, v)-radius))))
        if error > tolerance:
            raise ValueError("contact vertices outside cylinder tolerance_m")
        ids = mesh["triangles"]
        angle = np.arctan2(v, u)[ids]
        # Lift each short triangle independently. Choose its first vertex
        # as the anchor, then put its leftmost corner in [-pi, pi).
        angle -= 2*np.pi*np.rint((angle-angle[:, :1])/(2*np.pi))
        if np.any(np.ptp(angle, axis=1) >= np.pi):
            raise ValueError("split cylinder triangles spanning half a turn or more")
        angle -= 2*np.pi*np.floor((angle.min(axis=1, keepdims=True)+np.pi)/(2*np.pi))
        tri = np.stack((radius*angle, (x @ axis)[ids]), axis=2)
        if not charts:
            winding = np.sign(overlap._cross(tri[0, 1]-tri[0, 0], tri[0, 2]-tri[0, 0]))
        # Include periodic neighbours when checking for duplicate coverage.
        copies = np.concatenate((tri, tri+period))
        _, inv, areas = overlap._surface(copies.reshape(-1, 2),
                                         np.arange(6*len(tri)).reshape(-1, 3),
                                         -winding if charts else winding)
        charts.append((tri, inv[:len(tri)], areas[:len(tri)]))

    (ta, inva, aa), (tb, invb, ab) = charts
    ca, cb = np.zeros_like(aa), np.zeros_like(ab)
    samples = []
    for shift in (-period, np.zeros(2), period):
        shifted = tb+shift
        for i, j in overlap._pairs(ta, shifted):
            for area, part in overlap._clip(ta[i], shifted[j]):
                points = overlap.TRIANGLE_RULE @ part
                samples.append(dict(a_face=i, b_face=j, weight_m2=area/3,
                                    a_shape=overlap._shape(ta[i], inva[i], points),
                                    b_shape=overlap._shape(shifted[j], invb[j], points)))
                ca[i] += area
                cb[j] += area
    left, right = overlap._coverage(aa, ca, 1e-10), overlap._coverage(ab, cb, 1e-10)
    if full and (left["uncovered_faces"] or right["uncovered_faces"]):
        raise ValueError("incomplete coverage, specify overlap_m2 for partial contact")
    left["face_areas_m2"] = aa
    report = dict(area_m2=float(ca.sum()), plane_error_m=0., samples=samples, a=left, b=right)
    return report, dict(radius_m=radius, radial_error_m=error)


def _pressure_mass(surface, areas, corners, signed_Pa, slope_W_m2K_Pa, background_W_m2K=0.):
    """Integrate max(P1,0) times P2 products on each common subtriangle."""
    from .contact_heat import _positive
    if any(type(v) not in (float, int) or not 0 <= v < np.inf
           for v in (slope_W_m2K_Pa, background_W_m2K)):
        raise ValueError("give finite nonnegative pressure slope and background")
    pressure = np.asarray(signed_Pa, float)
    values = np.einsum("ijk,ik->ij", corners, pressure)
    triple = _moments(3, triple=True)
    i, j = np.triu_indices(3, 1)
    blocks = (areas*background_W_m2K)[:, None, None] * surface
    active = force = 0.
    for area, p, block in zip(areas, values, blocks):
        for tri in _positive(p):
            weight = area*abs(np.linalg.det(tri))
            bary = np.vstack((tri, (tri[i]+tri[j])/2))
            basis = np.column_stack((bary*(2*bary-1), 4*bary[:, i]*bary[:, j]))
            active += weight
            force += weight*float(np.mean(tri @ p))
            block += weight*slope_W_m2K_Pa*(basis.T @ (triple @ (bary @ p)) @ basis)
    return blocks, dict(pressed_m2=active, pressure_integral_N=force,
                        conductance_W_K=background_W_m2K*areas.sum()+slope_W_m2K_Pa*force)


def surface_pressure(result, *, frame, patch_index, step, kn_Pa_m, slope_W_m2K_Pa,
                     background_W_m2K=0.):
    """Prepare a surface_contact history step for a nonmatching P2 thermal law."""
    if (frame != result["frame"] or type(patch_index) is not int or patch_index < 0
            or type(step) is not int or not -len(result["history"]) <= step < len(result["history"])
            or type(kn_Pa_m) not in (float, int) or not 0 < kn_Pa_m < np.inf):
        raise ValueError("check frame, patch_index, step and positive kn_Pa_m")
    row = result["history"][step]
    mask = np.asarray(result["patch_index"]) == patch_index
    signed = -kn_Pa_m*np.asarray(row["effective_gap_m"])[mask]
    if (not mask.any() or not np.isfinite(signed).all()
            or not np.allclose(np.maximum(signed, 0.), np.asarray(row["pressure_Pa"])[mask],
                               rtol=1e-10, atol=0.)):
        raise ValueError("check selected pressure and contact stiffness")
    source = dict(frame=frame, step=step % len(result["history"]), patch_index=patch_index,
                  signed_Pa=signed.tolist())
    for key in ("sample_m", "weight_m2", "normal"):
        source[key] = np.asarray(result[key])[mask].tolist()
    return dict(surface_pressure=source, slope_W_m2K_Pa=slope_W_m2K_Pa,
                background_W_m2K=background_W_m2K)


def _transfer_pressure(a, source, areas, tolerance):
    """Pull back signed P1 pressures per face, conserving compression on development."""
    from . import overlap
    xyz = a["nodes_m"][a["triangles"]]
    n = 3*len(xyz)
    points = overlap._array(source["sample_m"], (n, 3), "sample_m").reshape(-1, 3, 3)
    normals = overlap._array(source["normal"], (n, 3), "normal").reshape(-1, 3, 3)
    weights = overlap._array(source["weight_m2"], (n,), "weight_m2").reshape(-1, 3)
    values = overlap._array(source["signed_Pa"], (n,), "signed_Pa").reshape(-1, 3)
    cross = np.cross(xyz[:, 1]-xyz[:, 0], xyz[:, 2]-xyz[:, 0])
    chord = np.linalg.norm(cross, axis=1)/2
    if (not np.allclose(weights, chord[:, None]/3, atol=0., rtol=1e-10)
            or not np.allclose(normals, (-cross/(2*chord[:, None]))[:, None], atol=1e-10, rtol=0.)):
        raise ValueError("check surface_pressure side A areas and inward normals")
    if not np.allclose(points, xyz, atol=tolerance, rtol=0.):
        if not np.allclose(points, overlap.TRIANGLE_RULE @ xyz, atol=tolerance, rtol=0.):
            raise ValueError("align surface_pressure samples with side A faces in vertex order")
        values = values @ np.linalg.inv(overlap.TRIANGLE_RULE).T
    return values if areas is None else values*(chord/areas)[:, None]


def _common(patch, expand, surface, spec, node_count):
    """Restrict both P2 traces to each clipped triangle in its own P2 basis."""
    from . import overlap
    if set(spec)-{"overlap_m2", "tolerance_m", "cylinder"} != {"faces", "other", "h_W_m2K", "nonmatching"}:
        raise ValueError("nonmatching needs faces, other and h_W_m2K")
    a, ia = patch(spec["faces"])
    b, ib = patch(spec["other"])
    if np.intersect1d(ia, ib).size:
        raise ValueError("use separate nodes for nonmatching contacts")
    expected = spec.get("overlap_m2")
    tolerance = spec.get("tolerance_m", 1e-10)
    details = {}
    if "cylinder" in spec:
        if not 0 <= tolerance < np.inf:
            raise ValueError("check tolerance_m")
        report, details = _cylinder(a, b, spec["cylinder"], tolerance, expected is None)
    else:
        report = overlap.solve("mesh", a, b, tolerance_m=tolerance,
                               samples=True, require_full=expected is None)
    if expected is not None and (type(expected) not in (float, int) or not 0 < expected < np.inf
                                 or abs(report["area_m2"]-expected) > 1e-9*expected):
        raise ValueError(f"check overlap_m2, resolved {report['area_m2']} m²")
    samples = report["samples"]
    h = spec["h_W_m2K"]
    if not samples or not (isinstance(h, dict) or 0 < h < np.inf):
        raise ValueError("positive overlap and conductance required")
    inverse = np.linalg.inv(overlap.TRIANGLE_RULE)
    i, j = np.triu_indices(3, 1)

    def trace(key, faces):
        corner = inverse @ np.array([r[key+"_shape"] for r in samples])
        bary = np.concatenate((corner, .5*(corner[:, i]+corner[:, j])), axis=1)
        shape = np.concatenate((bary*(2*bary-1), 4*bary[:, :, i]*bary[:, :, j]), axis=2)
        return expand(faces)[[r[key+"_face"] for r in samples]], shape, corner

    left, first, corners = trace("a", ia)
    right, second, _ = trace("b", ib)
    indices = np.hstack((left, right))
    jump = np.concatenate((first, -second), axis=2)
    weights = np.array([r["weight_m2"] for r in samples])
    if isinstance(h, dict):
        law = h.copy()
        if "surface_pressure" in law:
            source = law.pop("surface_pressure")
            if "signed_Pa" in law:
                raise ValueError("choose a single pressure source")
            areas = report["a"]["face_areas_m2"] if "cylinder" in spec else None
            values = _transfer_pressure(a, source, areas, tolerance)
            law["signed_Pa"] = values[[r["a_face"] for r in samples]]
            details["source"] = {k: source[k] for k in ("frame", "step", "patch_index")}
        else:
            p = np.asarray(law.get("signed_Pa"), float)
            if p.shape != (node_count,) or not np.isfinite(p).all():
                raise ValueError("give one finite signed_Pa per mesh vertex")
            law["signed_Pa"] = p[left[:, :3]]
        if set(law)-{"background_W_m2K"} != {"signed_Pa", "slope_W_m2K_Pa"}:
            raise ValueError("give pressure, slope_W_m2K_Pa and optional background_W_m2K")
        mass, audit = _pressure_mass(surface, 3*weights, corners, **law)
        details.update(audit)
        weighted = mass @ jump
        blocks = jump.transpose(0, 2, 1) @ weighted
        flow_weights = weighted.sum(axis=1)
    else:
        g = 3*h*weights
        blocks = (jump.transpose(0, 2, 1) @ surface @ jump)*g[:, None, None]
        flow_weights = g[:, None]*jump[:, 3:].mean(axis=1)
    summary = dict(**details, area_m2=report["area_m2"], plane_error_m=report["plane_error_m"],
                   uncovered_a_m2=report["a"]["uncovered_m2"],
                   uncovered_b_m2=report["b"]["uncovered_m2"],
                   covered_fraction_a=report["a"]["covered_fraction"],
                   covered_fraction_b=report["b"]["covered_fraction"])
    return indices, blocks, summary, flow_weights


def _operators(nodes_m, tetrahedra, material_ids, conductivity_W_mK, reference_K,
               fluxes, baths, contacts, generation_W_m3, capacity_J_m3K):
    x = np.asarray(nodes_m, float)
    cells = np.asarray(tetrahedra)
    mat = np.asarray(material_ids)
    from . import _conductivity
    k = _conductivity.field(conductivity_W_mK, len(conductivity_W_mK))
    _conductivity.positive(k)
    if (x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all()
            or cells.ndim != 2 or cells.shape[1] != 4 or cells.dtype.kind not in 'iu'
            or not len(cells) or not np.array_equal(np.unique(cells), np.arange(len(x)))
            or mat.shape != (len(cells),) or mat.dtype.kind not in 'iu' or min(mat) < 0
            or max(mat) >= len(k)
            or not 0 < reference_K < np.inf):
        raise ValueError("check mesh, positive conductivity per material and reference_K")
    jac = x[cells[:, 1:]]-x[cells[:, :1]]
    vol = np.linalg.det(jac)/6
    if min(vol) <= 0:
        raise ValueError("positive tetrahedra required")
    edges = sorted({tuple(sorted(e)) for c in cells for e in combinations(c, 2)})
    ids = {e: i for i, e in enumerate(edges, len(x))}
    size = len(x)+len(edges)
    boundary = Counter(tuple(sorted(f)) for c in cells for f in combinations(c, 3))

    def expand(rows):
        return np.array([list(row)+[ids[tuple(sorted(e))] for e in combinations(row, 2)]
                         for row in rows])

    def patch(faces):
        f = np.asarray(faces)
        if (f.ndim != 2 or f.shape[1] != 3 or not len(f) or f.dtype.kind not in 'iu'
                or any(boundary[tuple(sorted(row))] != 1 for row in f)
                or len(np.unique(np.sort(f, axis=1), axis=0)) != len(f)):
            raise ValueError("give distinct exterior triangular faces")
        a, b, c = x[f].transpose(1, 0, 2)
        return expand(f), np.linalg.norm(np.cross(b-a, c-a), axis=1)/2

    def assemble(dofs, local):
        i, j = np.broadcast_arrays(dofs[:, :, None], dofs[:, None, :])
        return coo_matrix((local.ravel(), (i.ravel(), j.ravel())), shape=(size, size)).tocsr()

    dofs = expand(cells)
    mass, mixed = _moments(4)
    surface, _ = _moments(3)
    weights = np.r_[np.zeros(3), np.ones(3)/3]
    inv = np.linalg.inv(jac).transpose(0, 2, 1)
    grad = np.concatenate((-inv.sum(axis=1, keepdims=True), inv), axis=1)
    # Four symmetric points integrate gradient products exactly.
    local = np.zeros((len(cells), 10, 10))
    for w in np.eye(4)/np.sqrt(5)+(1-1/np.sqrt(5))/4:
        edge_grad = np.stack([4*(w[i]*grad[:, j]+w[j]*grad[:, i])
                              for i, j in combinations(range(4), 2)], axis=1)
        B = np.concatenate(((4*w-1)[:, None]*grad, edge_grad), axis=1)
        weighted = B if k.ndim == 1 else B @ k[mat]
        local += weighted @ B.transpose(0, 2, 1)/4
    scale = vol*k[mat] if k.ndim == 1 else vol
    K = assemble(dofs, local*scale[:, None, None])
    rhs = np.zeros(size)
    power = np.broadcast_to(generation_W_m3, vol.shape)*vol
    np.add.at(rhs, dofs, power[:, None]*mass.sum(axis=1))
    for spec in fluxes:
        if set(spec)=={"faces","samples_W"}:
            f,_ = patch(spec["faces"])
            rows = np.asarray(spec["samples_W"],float)
            if (len(f)!=1 or rows.ndim!=2 or rows.shape[1]!=4 or not len(rows)
                    or not np.isfinite(rows).all() or np.any(rows[:,:3]<-1e-10)
                    or np.any(abs(rows[:,:3].sum(axis=1)-1)>1e-10)):
                raise ValueError("one face and barycentric sample triples with watts required")
            w = rows[:,:3]
            shapes = np.column_stack([w*(2*w-1),*(4*w[:,i]*w[:,j] for i,j in combinations(range(3),2))])
            rhs[f[0]] += rows[:,3]@shapes
            continue
        if set(spec) != {"faces", "inward_W_m2"}:
            raise ValueError("flux needs faces and inward_W_m2")
        f, area = patch(spec["faces"])
        np.add.at(rhs, f, area[:, None]*weights*spec["inward_W_m2"])
    input_W = float(rhs.sum())
    links = []
    read_patch = None
    for joined, specs in ((False, baths), (True, contacts)):
        for spec in specs:
            if joined and spec.get("nonmatching") is True:
                if read_patch is None:
                    from .assembly import _patch_reader
                    read_patch = _patch_reader(x, cells)
                pair, blocks, summary, flow_weights = _common(read_patch, expand, surface, spec, len(x))
                K += assemble(pair, blocks)
                links.append((pair, summary, flow_weights))
                continue
            if set(spec) != {"faces", "h_W_m2K", "other" if joined else "bath_K"}:
                raise ValueError("give faces, h_W_m2K and bath_K or matched other")
            f, area = patch(spec["faces"])
            h = spec["h_W_m2K"]
            if not 0 < h < np.inf:
                raise ValueError("positive conductance required")
            g = area*h
            if joined:
                other, _ = patch(spec["other"])
                if (other.shape != f.shape or np.intersect1d(f, other).size
                        or not np.array_equal(x[f[:, :3]], x[other[:, :3]])):
                    raise ValueError("match distinct coincident vertices in corresponding order")
                jump = np.block([[surface, -surface], [-surface, surface]])
                K += assemble(np.hstack((f, other)), g[:, None, None]*jump)
                links.append((f, other, g))
            else:
                if not 0 < spec["bath_K"] < np.inf:
                    raise ValueError("positive bath_K required")
                K += assemble(f, g[:, None, None]*surface)
                bath = spec["bath_K"]-reference_K
                np.add.at(rhs, f, g[:, None]*weights*bath)
                links.append((f, bath, g))
    if not np.isfinite(rhs).all():
        raise ValueError("finite heat input required")
    M = None
    if capacity_J_m3K is not None:
        capacity = np.asarray(capacity_J_m3K, float)
        if capacity.shape != (len(k),) or not np.isfinite(capacity).all() or min(capacity) <= 0:
            raise ValueError("positive material capacities required")
        M = assemble(dofs, (vol*capacity[mat])[:, None, None]*mass)
    return K, M, rhs, links, dofs, edges, mass, mixed, weights, input_W


def _nonlinear(nodes, ids, conductivity, law, dofs, mass, reference):
    """Integrate the affine conductivity increment and its tangent exactly."""
    from . import _conductivity, _sparse

    k = _conductivity.field(conductivity, len(conductivity))
    if "tables" in law:
        from ._quadratic_tables import build
        return build(nodes, dofs, ids, k, reference, storage=False, **law)
    model = _conductivity.Law(dofs, np.asarray(ids).tolist(), k, **law)
    slope = model.slopes[model.ids]
    if slope.ndim == 1:
        slope = slope[:, None, None]*np.eye(3)
    vertices = np.asarray(nodes, float)[dofs[:, :4]]
    jac = vertices[:, 1:]-vertices[:, :1]
    volume = np.linalg.det(jac)/6
    inv = np.linalg.inv(jac).transpose(0, 2, 1)
    grad = np.concatenate((-inv.sum(axis=1, keepdims=True), inv), axis=1)
    pairs = list(combinations(range(4), 2))
    eye = np.eye(4)
    samples = np.vstack((eye, [(eye[i]+eye[j])/2 for i,j in pairs]))

    def correction_at(d):
        values = d[dofs]
        # Gradient products are quadratic. Interpolate them at all ten
        # P2 nodes, then pair with the P2 temperature via the mass matrix.
        change = (values+(reference-model.ref)[:, None]) @ mass
        blocks = np.zeros((len(dofs),10,10))
        tangent = np.zeros_like(blocks)
        for i, w in enumerate(samples):
            edge = np.stack([4*(w[a]*grad[:, b]+w[b]*grad[:, a]) for a,b in pairs], axis=1)
            B = np.concatenate(((4*w-1)[:, None]*grad, edge), axis=1)
            local = (B @ slope @ B.transpose(0,2,1))*volume[:,None,None]
            blocks += change[:, i,None,None]*local
            tangent += (local @ values[:,:,None])*mass[i]
        correction = _sparse.matrix(dofs, blocks, len(d))
        return correction @ d, correction+_sparse.matrix(dofs, tangent, len(d))

    return correction_at, model.check


def _storage(nodes, dofs, ids, capacity, law, reference):
    from . import _capacity, _sparse

    if "tables" in law:
        from ._quadratic_tables import build
        return build(nodes, dofs, ids, np.asarray(capacity, float), reference,
                     storage=True, **law)
    model = _capacity.Law(np.asarray(nodes, float), dofs[:, :4], np.asarray(ids),
                          capacity, **law)
    triple = _moments(4, triple=True)
    scale = 4*model.weight*model.slope

    def check(temp):
        t = temp[dofs]
        if np.any(t.min(axis=1)<model.bounds[:,0]) or np.any(t.max(axis=1)>model.bounds[:,1]):
            raise ValueError("P2 node outside capacity range_K")

    def correction_at(d, old, dt):
        # Exact secant of enthalpy and its endpoint derivative. The
        # constant part of the capacity is already in the mass matrix.
        change = (d-old)[dofs]
        end = d[dofs]+(reference-model.ref)[:,None]
        blocks = (end @ triple.reshape(10,-1)).reshape(-1,10,10)
        blocks *= (scale/dt)[:,None,None]
        secant = blocks - ((change @ triple.reshape(10,-1)).reshape(-1,10,10)
                           * (scale/(2*dt))[:,None,None])
        local = np.einsum("eij,ej->ei", secant, change)
        rate = np.bincount(dofs.ravel(), local.ravel(), minlength=len(d))
        return rate, _sparse.matrix(dofs, blocks, len(d))

    return correction_at, check


def _advance(matrix, force, conduction, storage, old, dt, reference):
    d = spsolve(matrix, force)
    if conduction is None and storage is None:
        return d, {}, 0.
    for iteration in range(1,31):
        residual = force-matrix @ d
        tangent = matrix
        if conduction:
            extra, jac = conduction[0](d)
            residual -= extra
            tangent = tangent+jac
        if storage:
            extra, jac = storage[0](d, old, dt)
            residual -= extra
            tangent = tangent+jac
        step = spsolve(tangent, residual)
        d += step
        error = float(np.max(np.abs(step)))
        if error <= 1e-10:
            for model in (conduction, storage):
                if model:
                    model[1](reference+d)
            rate = float(storage[0](d, old, dt)[0].sum()) if storage else 0.
            return d, dict(newton_iterations=iteration, last_update_K=error), rate
    raise ValueError("unresolved P2 thermal iteration")


def _load(schedule):
    import json
    load = next(schedule, None)
    if not isinstance(load, dict) or load.keys()-{"fluxes","baths","contacts","generation_W_m3"}:
        raise ValueError("give one thermal load dictionary per interval")
    return json.loads(json.dumps(load, allow_nan=False, default=lambda x: x.tolist()))


def _steps(nodes_m, tetrahedra, material_ids, conductivity_W_mK, reference_K,
          fluxes=(), baths=(), contacts=(), generation_W_m3=0.,
          times_s=None, initial_K=None, capacity_J_m3K=None, *, conductivity_law=None, capacity_law=None, loads=None, restart_delta=None, live=False):
    """Yield each accepted field and its energy balance."""
    K, M, rhs, links, dofs, edges, mass, mixed, weights, input_W = _operators(
        nodes_m, tetrahedra, material_ids, conductivity_W_mK, reference_K,
        fluxes, baths, contacts, generation_W_m3, capacity_J_m3K)
    size = len(rhs)
    conduction = None if conductivity_law is None else _nonlinear(
        nodes_m, material_ids, conductivity_W_mK, conductivity_law, dofs, mass, reference_K)
    schedule = None if loads is None else iter(loads)
    storage = previous = dt = None
    if times_s is None:
        if capacity_law is not None:
            raise ValueError("capacity law requires transient times")
        if schedule is not None:
            raise ValueError("loads require transient times")
        if not baths or initial_K is not None or capacity_J_m3K is not None:
            raise ValueError("steady conduction requires baths and no transient inputs")
        from scipy.sparse.csgraph import connected_components
        count, labels = connected_components(K, directed=False)
        if len(np.unique(labels[np.concatenate([f.ravel() for f, _, _ in links[:len(baths)]])])) < count:
            raise ValueError("each connected component needs a bath")
        times = [None, None]
    else:
        times = times_s if live else np.asarray(times_s, float)
        if not live and (times.ndim != 1 or len(times) < 2):
            raise ValueError("give at least two times")
        if (M is None
                or initial_K is None or not 0 < initial_K < np.inf):
            raise ValueError("increasing times, material capacities and uniform positive initial_K required")
        d = np.full(size, initial_K-reference_K, dtype=float)
        if restart_delta is not None:
            d = np.asarray(restart_delta, float)
            if d.shape != (size,) or not np.isfinite(d).all() or min(d)+reference_K <= 0:
                raise ValueError("invalid restart temperatures")
        if capacity_law is not None:
            storage = _storage(nodes_m, dofs, material_ids, capacity_J_m3K, capacity_law, reference_K)
            storage[1](reference_K+d)
    for start, end in pairwise(times):
        if times_s is not None and not (np.isfinite(start) and np.isfinite(end) and start < end):
            raise ValueError("increasing times required")
        bath_count = len(baths)
        if schedule is not None:
            load = _load(schedule)
            active = load.get("baths", baths)
            bath_count = len(active)
            K, _, rhs, links, *_, input_W = _operators(
                nodes_m, tetrahedra, material_ids, conductivity_W_mK, reference_K,
                load.get("fluxes", fluxes), active, load.get("contacts", contacts),
                load.get("generation_W_m3", generation_W_m3), None)
        matrix, force = K, rhs
        if end is not None:
            dt = end-start
            A = M/dt
            previous = d
            matrix, force = K+A, rhs+A @ previous
        d, diagnostics, stored = _advance(matrix, force, conduction, storage, previous, dt, reference_K)
        if end is not None:
            stored += float((A @ (d-previous)).sum())
        if not np.isfinite(d).all() or min(d)+reference_K <= 0:
            raise ValueError("unresolved or nonpositive nodal temperature")
        flow = []
        coverage = {}
        for i, (f, b, g) in enumerate(links):
            if isinstance(b, dict):
                coverage[str(i-bath_count)] = b
                flow.append(float((g*d[f]).sum()))
            else:
                flow.append(float(g @ ((d[f]-(d[b] if isinstance(b, np.ndarray) else b)) @ weights)))
        if coverage:
            diagnostics["contact_coverage"] = coverage
        row = dict(**diagnostics, time_s=end, bath_W=flow[:bath_count], contact_W=flow[bath_count:],
                            storage_W=stored, imbalance_W=input_W-stored-sum(flow[:bath_count]))
        if schedule is not None:
            row.update(load=load, input_W=input_W)
        yield row, d, dofs, edges, mass, mixed, input_W
    if schedule is not None and any(True for _ in schedule):
        raise ValueError("extra thermal loads")


def solve(nodes_m, tetrahedra, material_ids, conductivity_W_mK, reference_K,
          fluxes=(), baths=(), contacts=(), generation_W_m3=0.,
          times_s=None, initial_K=None, capacity_J_m3K=None, *, conductivity_law=None, capacity_law=None, loads=None):
    """Optional interval overrides. Return temperatures and solid.solve moments."""
    steps = _steps(**locals())
    history = []
    for row, d, dofs, edges, mass, mixed, input_W in steps:
        history.append(row)
    values = d[dofs]
    means = values @ mass.sum(axis=1)
    centered = values-means[:, None]
    covariance = centered @ mixed
    covariance -= covariance.mean(axis=1, keepdims=True)
    return dict(reference_K=reference_K, input_W=input_W, history=history,
                temperature_K=(reference_K+d[:len(nodes_m)]).tolist(), mid_edges=np.array(edges).tolist(),
                mid_temperature_K=(reference_K+d[len(nodes_m):]).tolist(),
                moments=dict(cell_mean_K=means.tolist(), cell_covariance_K=covariance.tolist(),
                             cell_variance_K2=((centered @ mass)*centered).sum(axis=1).tolist()))


def stream(directory, *, frame, source, revision, block_rows=65536, **case):
    """Write transient temperatures and absolute cell means as the solver advances."""
    from .field_store import write_blocks

    if type(block_rows) is not int or block_rows < 1 or case.get("times_s") is None:
        raise ValueError("give transient times_s and positive block_rows")
    steps = _steps(**case)
    first = next(steps)
    _, d, dofs, edges, mass, _, input_W = first
    n, m = len(d), len(dofs)
    accepted = chain((first,), steps)
    del first, d
    count = len(case["times_s"])-1
    ref = case["reference_K"]
    fields = {}

    def declare(name, unit, shape, dtype="float64"):
        fields[name] = dict(path=name, unit=unit, shape=shape, dtype=dtype)

    declare("x", "m", [len(case["nodes_m"]), 3])
    declare("t", "index", [m,4], "int64")
    declare("mid_edges", "index", [len(edges),2], "int64")
    declare("temperature", "K", [count*n])
    declare("cell_mean", "K", [count*m])
    declare("interval", "s", [count,2])
    declare("peak", "K", [count])
    for name in ("input", "stored", "rejected", "imbalance"):
        declare(name, "J", [count])

    def chunks():
        for name, values in (("x", case["nodes_m"]), ("t", case["tetrahedra"]), ("mid_edges", edges)):
            for i in range(0, len(values), block_rows):
                yield name, i, values[i:i+block_rows]
        weights = mass.sum(axis=1)
        for j, (row, delta, *_) in enumerate(accepted):
            for i in range(0, n, block_rows):
                yield "temperature", j*n+i, ref+delta[i:i+block_rows]
            for i in range(0, m, block_rows):
                yield "cell_mean", j*m+i, ref+delta[dofs[i:i+block_rows]] @ weights
            start = float(case["times_s"][j])
            dt = row["time_s"]-start
            yield "interval", j, [[start,row["time_s"]]]
            yield "peak", j, [ref+delta.max()]
            yield "input", j, [dt*row.get("input_W", input_W)]
            yield "stored", j, [dt*row["storage_W"]]
            yield "rejected", j, [dt*sum(row["bath_W"])]
            yield "imbalance", j, [dt*row["imbalance_W"]]

    return write_blocks(directory, fields, chunks(), frame=frame, source=source, revision=revision)


def journal(directory, *, frame, source, revision, times_s, resume=False, loads=None, **case):
    """Publish one P2 field per interval. Replay the clock prefix on resume."""
    import json
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from . import field_store as store

    if not all(isinstance(s,str) and s.strip() for s in (frame, source, revision)):
        raise ValueError("name frame, source and revision")
    if {"restart_delta", "live"} & case.keys():
        raise ValueError("restart state comes from the journal")
    schedule = None if loads is None else iter(loads)
    clock = map(float, times_s)
    origin = next(clock, None)
    if origin is None or not np.isfinite(origin):
        raise ValueError("give a finite start time")
    spec = dict(format="os-physics/p2-heat-1", frame=frame, source=source,
                revision=revision, start_s=origin, case=case)
    spec = json.loads(json.dumps(spec, allow_nan=False, default=lambda x: x.tolist()))
    root = Path(directory)
    record = root/"case.json"
    if resume:
        if json.loads(record.read_text(encoding="utf8")) != spec:
            raise ValueError("heat model or provenance changed")
    else:
        root.mkdir()
        store._json(record, spec)
    key = store._digest(record)
    previous = origin
    count = 0
    last = None
    for last in sorted(root.glob("step-*")):
        if last.name != f"step-{count:09d}":
            raise ValueError("missing heat step")
        row = store._read_step(last, key)
        if row["start_s"] != previous or row["time_s"] != next(clock, None):
            raise ValueError("heat clock prefix changed")
        if row.get("load") != (None if schedule is None else _load(schedule)):
            raise ValueError("heat load prefix changed")
        previous = row["time_s"]
        count += 1
    delta = None if last is None else store.array(last, "delta")
    fields = {name:dict(path=name, unit="K", dtype="float64")
              for name in ("delta", "temperature", "cell_mean")}
    for row, d, dofs, edges, mass, _, watts in _steps(
            **case, times_s=chain([previous], clock), restart_delta=delta, live=True, loads=schedule):
        target = root/f"step-{count:09d}"
        ref = case["reference_K"]
        row.update(start_s=previous, input_W=watts, peak_K=float(ref+d.max()))
        with TemporaryDirectory(dir=root) as work:
            stage = Path(work)/"stage"
            data = dict(delta=d, temperature=ref+d, cell_mean=ref+d[dofs] @ mass.sum(axis=1))
            store.write(stage, data, fields, frame=frame, source=source, revision=revision)
            store._json(stage/"row.json", row)
            store._json(stage/"checks.json", dict(case=key, step=target.name,
                        files={p.name:store._digest(p) for p in stage.iterdir()}))
            stage.rename(target)
        previous = row["time_s"]
        count += 1
    return dict(completed=count, time_s=previous)


def feedback(thermal, structure, patch, steps, vertex_indices, *, frame,
             slope_W_m2K_Pa, background_W_m2K=0., tolerance_K=1e-7,
             relaxation=1., max_iterations=50):
    """Iterate one frictionless P1 support against one nonmatching thermal contact."""
    from . import surface_contact

    ids = np.asarray(vertex_indices)
    nodes = np.asarray(thermal["nodes_m"])
    if (ids.dtype.kind not in "iu" or ids.shape != (len(structure["nodes_m"]),)
            or len(np.unique(ids)) != len(ids) or ids.min() < 0 or ids.max() >= len(nodes)
            or not np.array_equal(nodes[ids],structure["nodes_m"]) or structure["frame"] != frame):
        raise ValueError("map each structural vertex to its exact thermal position in frame")
    if (structure.get("order",1) != 1 or "delta_K" in structure or patch["mu"] != 0
            or len(thermal["contacts"]) != 1 or "loads" in thermal):
        raise ValueError("use one frictionless P1 patch and one constant thermal schedule")
    if (not 0 < tolerance_K < np.inf or not 0 < relaxation <= 1
            or type(max_iterations) is not int or max_iterations < 1):
        raise ValueError("check coupling tolerance, relaxation and iteration count")
    clock = thermal["times_s"]
    if len(clock) != len(steps)+1 or not steps:
        raise ValueError("give one mechanical step per thermal interval")
    contact, = thermal["contacts"]
    if ("h_W_m2K" in contact or not contact.get("nonmatching")
            or not np.array_equal(ids[np.asarray(patch["faces"])],contact["faces"])):
        raise ValueError("align side A faces by vertex index and leave h_W_m2K for feedback")
    ref = thermal["reference_K"]
    guess = np.full(len(ids),thermal["initial_K"]-ref,dtype=float)
    prior = None
    history = []
    for step,(start,end) in zip(steps,pairwise(clock)):
        for iteration in range(1,max_iterations+1):
            solid = surface_contact.solve(dict(structure,delta_K=guess.tolist()),[patch],[step])
            law = surface_pressure(solid,frame=frame,patch_index=0,step=0,kn_Pa_m=patch["kn_Pa_m"],
                                   slope_W_m2K_Pa=slope_W_m2K_Pa,
                                   background_W_m2K=background_W_m2K)
            job = dict(thermal,contacts=[dict(contact,h_W_m2K=law)],times_s=[start,end])
            # Hold the previous accepted P2 field fixed throughout this interval.
            row,d,_,edges,*_ = next(_steps(**job,restart_delta=prior))
            change = d[ids]-guess
            mismatch = float(np.max(np.abs(change)))
            if mismatch <= tolerance_K:
                break
            guess += relaxation*change
        else:
            raise RuntimeError(f"contact feedback unresolved at {end} s, mismatch {mismatch} K")
        row.update(coupling_iterations=iteration,mismatch_K=mismatch,
                   mechanical_delta_K=guess.tolist(),mechanical=solid["history"][0],
                   temperature_K=(d[:len(nodes)]+ref).tolist(),
                   mid_temperature_K=(d[len(nodes):]+ref).tolist())
        history.append(row)
        prior = d
        guess = d[ids]
    return dict(history=history,mid_edges=np.asarray(edges).tolist(),frame=frame,reference_K=ref)
