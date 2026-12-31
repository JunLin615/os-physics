"""Consistent P2 operators for moving, planar paired or rigid thermal supports."""
from itertools import combinations

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import spsolve

from . import quadratic_heat, solid
from ._stops import _integration


def interfaces(x, cells, edges, patches, frame):
    from .surface_contact import _interfaces
    # Reuse exterior, orientation, partner and material checks at the vertices.
    plain = [{k:v for k,v in p.items() if k != "interior_level"} for p in patches]
    from .overlap import TRIANGLE_RULE
    owner, areas, normals, params, baths, jump, _, reports = _interfaces(x, cells, plain, True, frame)
    inverse = np.linalg.inv(TRIANGLE_RULE)
    mids = {e:i for i,e in enumerate(edges,len(x))}
    pos, weights, vertex, index = [], [], [], []
    entries = [([],[],[]), ([],[],[])]

    def pieces(i, patch):
        # A P1 overlap stores three linear traces per clipped triangle.
        # Recover barycentrics on both parent faces before evaluating P2.
        starts = np.flatnonzero(owner == i)[::3]
        if not patch.get("nonmatching"):
            for j, start in enumerate(starts):
                sides = [(patch["faces"][j], np.eye(3))]
                if patch.get("other") is not None:
                    sides.append((patch["other"][j], np.eye(3)))
                yield start, sides
            return
        report = reports[str(i)]
        first = set(report["a"]["nodes"])
        for key, name in (("a", "faces"), ("b", "other")):
            edge_ids = {mids[tuple(sorted(e))] for face in patch[name] for e in combinations(face, 2)}
            report[key]["nodes"].extend(sorted(edge_ids))
        for start in starts:
            block = jump[start:start+3]
            sides = []
            for side, sign in ((True, 1), (False, -1)):
                nodes = sorted({n for n in block.indices if (n in first) == side})
                if len(nodes) != 3:
                    raise ValueError("unresolved overlap triangle for P2")
                sides.append((nodes, sign*inverse @ block[:, nodes].toarray()))
            yield start, sides

    for i,p in enumerate(patches):
        depth = p.get("interior_level", 0)
        if type(depth) is not int or not 0 <= depth <= 5:
            raise ValueError("P2 interior_level must be an integer in [0,5]")
        for start, sides in pieces(i, p):
            for local, w in _integration(depth):
                for (ids, corners), (rows, cols, data) in zip(sides, entries):
                    l = local @ corners
                    shape = [*(l*(2*l-1)), *(4*a*b for a,b in combinations(l,2))]
                    rows.extend([len(pos)]*6)
                    cols.extend(ids)
                    cols.extend(mids[tuple(sorted(e))] for e in combinations(ids,2))
                    data.extend(shape)
                face, corners = sides[0]
                pos.append(local @ corners @ x[face])
                index.append(i)
                vertex.append(start)
                weights.append(w*3*areas[start])
    a,b = [coo_matrix((data,(rows,cols)), shape=(len(pos),len(x)+len(edges))).tocsr()
           for rows,cols,data in entries]
    return (np.array(index, int), np.array(weights), normals[vertex], params[:,vertex], baths[vertex],
            a-b, np.array(pos).reshape(-1, 3), reports, a, b)


def expansion(structure, records, size):
    # B is affine. Integrate its vertex values against <lambda_i N_j>.
    _, mixed = quadratic_heat._moments(4)
    x = np.asarray(structure["nodes_m"])
    strains = np.array([structure["alpha_laws"][i][0] for i in structure["material_ids"]])
    blocks = []
    for (_,_,D,_,V), e, cell in zip(records, strains, structure["tetrahedra"]):
        vertices = x[cell]
        inv = np.linalg.inv(vertices[1:]-vertices[0]).T
        grad = np.vstack((-inv.sum(axis=0),inv))
        B = solid._quadratic_B(grad, np.eye(4))
        blocks.append(V*(B.transpose(0,2,1) @ (D @ e)).T @ mixed.T)
    rows = np.array([r[0] for r in records])
    cols = rows[:,::3]//3
    operator = coo_matrix((np.ravel(blocks), (np.repeat(rows,10), np.tile(cols,(1,30)).ravel())),
                          shape=(size,size//3)).tocsr()

    def update(delta):
        mean = delta[cols] @ mixed.sum(axis=1)
        return operator @ delta, mean[:,None]*strains
    return update


def thermal(structure, x, *, conductivity_W_mK, capacity_J_m3K, reference_K, initial_K,
            times_s, fluxes=(), baths=(), generation_W_m3=0., initial_mid_K=None):
    walls = [dict(faces=b["faces"], bath_K=b["temperature_K"], h_W_m2K=b["conductance_W_m2K"])
             for b in baths]
    K,M,rhs,links,_,edges,_,_,weights,input_W = quadratic_heat._operators(
        x, structure["tetrahedra"], structure["material_ids"], conductivity_W_mK, reference_K,
        fluxes, walls, (), generation_W_m3, capacity_J_m3K)
    initial = np.broadcast_to(np.asarray(initial_K, float),(len(x),))
    if M is None or not np.isfinite(initial).all() or min(initial) <= 0:
        raise ValueError("P2 needs positive capacity and positive initial_K")
    mid = initial[np.asarray(edges)].mean(axis=1) if initial_mid_K is None else np.asarray(initial_mid_K, float)
    if mid.shape != (len(edges),) or not np.isfinite(mid).all() or min(mid) <= 0:
        raise ValueError("give positive initial_mid_K in sorted edge order")
    initial = np.r_[initial, mid]

    def balance(G, baths, conductance, extra, previous, dt, **unused):
        A = M/dt
        H = K + A + G.T @ diags(conductance) @ G
        # For a paired face the reference cancels in the temperature jump.
        ambient = np.where(baths > 0, baths-reference_K, 0.)
        load = rhs + extra + A @ (previous-reference_K) + G.T @ (conductance*ambient)
        d = spsolve(H, load)
        t = reference_K+d
        if not np.isfinite(t).all() or min(t) <= 0:
            raise ValueError("unresolved or nonpositive P2 temperatures")
        flow = conductance*(G @ d-ambient)
        losses = [float(g @ (d[f] @ weights-b)) for f,b,g in links]
        rejected = float(sum(losses)+flow[baths>0].sum())
        stored = float((A @ (d-(previous-reference_K))).sum())
        power = float(input_W+extra.sum())
        net = stored+rejected-power
        return t, dict(input_W=power, temperature_K=t[:len(x)].tolist(),
                       mid_temperature_K=t[len(x):].tolist(), bath_out_W=losses,
                       heat_out_W=flow.tolist(), balance_W=net, residual_W=float(max(abs(H @ d-load))),
                       input_J=dt*power, stored_J=dt*stored, rejected_J=dt*rejected, imbalance_J=-dt*net)
    return balance, initial, np.asarray(M.sum(axis=1)).ravel()


def resultants(count, index, positions, area, nodal, pressure):
    rows = []
    for i in range(count):
        s = index == i
        rows.append(dict(area_m2=float(area[s].sum()), closed_m2=float(area[s & (pressure>0)].sum()),
                         force_N=nodal[s].sum(axis=0).tolist(),
                         moment_Nm=np.cross(positions[s],nodal[s]).sum(axis=0).tolist()))
    return rows


def audit_mesh(x, cells, patches, frame, thermal, volume):
    """Rebuild sampling order and integrate external inputs from geometry."""
    edges = sorted({tuple(sorted(e)) for c in cells for e in combinations(c, 2)})
    ids = {e: i for i, e in enumerate(edges)}
    indices = [[ids[tuple(sorted(e))] for e in combinations(c, 2)] for c in cells]
    index = interfaces(x, cells.tolist(), edges, patches, frame)[0]
    power = float(volume @ np.broadcast_to(thermal.get("generation_W_m3", 0.), volume.shape))
    for flux in thermal.get("fluxes", ()):
        a, b, c = x[flux["faces"]].transpose(1, 0, 2)
        area = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
        power += float(np.sum(area*flux["inward_W_m2"]))
    return index, (np.array(edges), indices), power


def stop_load(structure, x, edges, specs):
    """Prepare grid rays and consistent P2 heat loads on reference faces."""
    from collections import Counter
    from .instrument import solid_stop

    if not isinstance(specs, dict) or not specs:
        raise ValueError("give named solid_stops")
    boundary = Counter(tuple(sorted(f)) for tet in structure["tetrahedra"]
                       for f in combinations(tet, 3))
    edge_ids = {tuple(sorted(e)): len(x)+i for i, e in enumerate(edges)}
    targets = {}
    for name, spec in specs.items():
        faces = spec["faces"]
        if (spec["frame"] != structure["frame"] or len(spec["patches"]) != len(faces)
                or any(boundary[tuple(sorted(f))] != 1 for f in faces)):
            raise ValueError("solid_stops need aligned exterior faces in the structure frame")
        targets[name] = [[edge_ids[tuple(sorted(e))] for e in combinations(f, 2)] for f in faces]

    def evaluate(u):
        moved = u.reshape(-1, 3)
        watts = np.zeros(len(moved))
        reports = {}
        for name, spec in specs.items():
            args = dict(spec)
            patches = args.pop("patches")
            report = solid_stop(**args, nodes_m=x, displacement_m=moved[:len(x)],
                                mid_edges=edges, mid_displacement_m=moved[len(x):])
            report.update(geometry="coupled", faces=spec["faces"], patches=patches)
            reports[name] = report
            # Uniform flux on a P2 triangle integrates to zero at each
            # vertex and one third of the total at each edge midpoint.
            np.add.at(watts, targets[name], np.asarray(report["absorbed_W"])[:, None]/3)
        return watts, reports
    return evaluate
