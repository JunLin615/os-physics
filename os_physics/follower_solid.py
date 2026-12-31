"""Quasistatic, thermally expanding P1 bodies with current-surface contact."""
import hashlib
import json

import numpy as np
from scipy import sparse

from . import _sparse, follower_contact, mesh_project, solid
from .overlap import TRIANGLE_RULE, _array


def _positive(value, name):
    if not 0 < value < np.inf:
        raise ValueError(f"need positive finite {name}")
    return value


def _body(data, start, *, skin, fixed_axes, material, reference_K, initial_K,
          conductivity_W_mK, capacity_J_m3K):
    x = np.asarray(data["nodes_m"])
    n = len(x)
    cells = np.asarray(data["tetrahedra"])
    fixed = set()
    for group, axes in fixed_axes.items():
        for axis in axes:
            if type(axis) is not int or axis not in range(3):
                raise ValueError("use axes 0,1,2")
            fixed.update(3*i+axis for i in data["node_sets"][group])
    _, K, _, free, records, _ = solid._assemble(
        x, cells, [material], [0]*len(cells), list(fixed), data["frame"])
    if free.size:
        _sparse.factor(K[free][:, free], "restrain each body even when open")
    # Exact constant-gradient stiffness and thermal strain load by mean T.
    vol = np.array([r[-1] for r in records])
    B = np.array([r[1] for r in records])
    D = records[0][2]
    expansion = material.get("alpha_per_K", 0.) * np.array([1, 1, 1, 0, 0, 0])
    grad = np.stack([B[:, j, j::3] for j in range(3)], axis=2)
    L = _sparse.matrix(cells, _positive(conductivity_W_mK, "k") *
                       vol[:, None, None]*(grad @ grad.transpose(0, 2, 1)), n)
    C = np.zeros(n)
    np.add.at(C, cells, vol[:, None]*_positive(capacity_J_m3K, "capacity")/4)
    f = vol[:, None]*(B.transpose(0, 2, 1) @ (D @ expansion))/4
    dofs = np.array([r[0] for r in records])
    H = sparse.coo_matrix((np.repeat(f.ravel(), 4),
                           (np.repeat(dofs.ravel(), 4), np.tile(cells, (1, 12)).ravel())),
                          shape=(3*n, n)).tocsr()
    T = np.broadcast_to(initial_K, (n,)).astype(float)
    triangles = np.array([tri for group in skin for tri in data["faces"][group]])
    return dict(x=x, cells=cells, B=B, D=D, dofs=dofs, expansion=expansion,
                ref=_positive(reference_K, "reference_K"), start=start, T=T,
                ids=slice(start, start+n), triangles=triangles, data=data,
                K=K, L=L, H=H, C=C, free=free+3*start)


def _loads(body, force, power, fixed, *, translation_m=(0, 0, 0), rotation=None,
           forces_N=None, heaters_W=None, fixed_K=None, loads_N=None, nodal_power_W=None):
    x = body["x"]
    if loads_N is not None:
        force[:] = _array(loads_N, x.shape, "loads_N")
    if nodal_power_W is not None:
        power[:] = _array(nodal_power_W, power.shape, "nodal_power_W")
    for dest, totals in [(force, forces_N), (power, heaters_W)]:
        for group, value in (totals or {}).items():
            tri = np.array(body["data"]["faces"][group])
            a, b, c = x[tri].transpose(1, 0, 2)
            w = np.linalg.norm(np.cross(b-a, c-a), axis=1)
            weights = np.repeat(w/(3*w.sum()), 3)
            total = _array(value, dest.shape[1:], "group total")
            np.add.at(dest, tri.ravel(), np.multiply.outer(weights, total))
    for group, value in (fixed_K or {}).items():
        for i in body["data"]["node_sets"][group]:
            if fixed.setdefault(i+body["start"], _positive(value, "fixed_K")) != value:
                raise ValueError("conflicting fixed_K")
    R = np.eye(3) if rotation is None else _array(rotation, (3,3), "rotation")
    if np.linalg.det(R) <= 0 or np.max(abs(R.T @ R-np.eye(3))) > 1e-12:
        raise ValueError("give a proper orthogonal rotation")
    body["R"] = R
    return x @ R.T + _array(translation_m, (3,), "translation_m")


def _tangents(samples, parts, skins, search, n):
    # Freeze partner, normal, area and barycentric coordinates for ONE correction.
    nodes, weights, directions, k, h = [], [], [], [], []
    tangent_ids, tangent_rows, tangent_k = [], [], []
    for s in samples:
        if s.get("gap_m", np.inf) > 0 and not s.get("conduct_until_open"):
            continue
        a, b = s["source"], s["target"]
        j = s["target_face"]
        law = search[a][b]
        nodes.append(np.r_[skins[a]["rows"][s["face"]]+parts[a]["start"],
                           skins[b]["rows"][j]+parts[b]["start"]])
        shape = s.get("source_shape",TRIANGLE_RULE[s["quadrature"]%3])
        weights.append(np.r_[shape, -np.array(s["target_shape"])])
        def direction(d):
            return np.repeat([d @ parts[a]["R"], d @ parts[b]["R"]], 3, axis=0)
        directions.append(direction(skins[b]["n"][j]))
        if s.get("transport") == "carried" and not s["sliding"]:
            from .follower_friction import _axes
            for axis in _axes(skins[b], j):
                tangent_ids.append(len(nodes)-1)
                tangent_rows.append((np.array(weights[-1])[:, None]*direction(axis)).ravel())
                tangent_k.append(s["area_m2"]*law["friction"]["kt_Pa_m"])
        k.append(s["area_m2"]*law["kn_Pa_m"] if s["gap_m"]<=0 else 0.)
        conductance = law["h_W_m2K"]+law.get("slope_W_KN", 0.)*s["pressure_Pa"]
        h.append(0. if s.get("insulate_until_closed") else s["area_m2"]*conductance)
    if not nodes:
        return sparse.csr_matrix((3*n, 3*n)), sparse.csr_matrix((n, n))
    ids = (3*np.array(nodes)[:, :, None]+np.arange(3)).reshape(-1, 18)
    J = (np.array(weights)[:, :, None]*np.array(directions)).reshape(-1, 18)
    def normal(indices, rows, coeff, size):
        rows = sparse.csr_matrix((np.ravel(rows), np.ravel(indices),
                                  np.arange(len(rows)+1)*len(rows[0])), shape=(len(rows), size))
        return rows.T @ sparse.diags(coeff) @ rows
    stiffness = normal(ids, J, k, 3*n)
    if tangent_ids:
        stiffness += normal(ids[tangent_ids], tangent_rows, tangent_k, 3*n)
    return stiffness, normal(nodes, weights, h, n)


def _correction(A, residual, free):
    result = np.zeros_like(residual)
    if free.size:
        result[free] = _sparse.factor(A[free][:, free], "singular follower correction")(residual[free])
    return result


def _report(p, U, T, previous, placed, F, P, reaction, bath, contact, dt):
    i = p["ids"]
    d = U[i].ravel()[p["dofs"]]
    strain = np.einsum("ijk,ik->ij", p["B"], d)
    delta = T[i][p["cells"]].mean(axis=1)-p["ref"]
    stress = (strain-delta[:, None]*p["expansion"]) @ p["D"].T
    storage = float(p["C"] @ (T[i]-previous[i]))
    heat = float(P[i].sum()+bath[i].sum()+contact["heat_W"])
    reaction = reaction[i] @ p["R"].T
    loads = F[i]+reaction+contact["loads_N"]
    return dict(displacement_m=U[i].tolist(), current_m=(placed[i]+U[i] @ p["R"].T).tolist(),
                temperature_K=T[i].tolist(), stress_Pa=stress.tolist(),
                reaction_N=reaction.tolist(), thermostat_W=bath[i].tolist(),
                force_balance_N=loads.sum(axis=0).tolist(),
                reference_moment_balance_Nm=np.cross(placed[i], loads).sum(axis=0).tolist(),
                stored_J=storage, heater_J=float(P[i].sum()*dt),
                thermostat_J=float(bath[i].sum()*dt), contact_J=contact["heat_W"]*dt,
                balance_J=storage-heat*dt)


def _advance(parts, search, state, operators, *, dt_s, loads=None,
             tolerance_N=1e-7, tolerance_W=1e-9, max_iterations=40, relaxation=1.):
    dt = _positive(dt_s, "dt_s")
    _positive(tolerance_N, "tolerance_N")
    _positive(tolerance_W, "tolerance_W")
    if not 0 < relaxation <= 1 or type(max_iterations) is not int or max_iterations < 1:
        raise ValueError("give relaxation in (0,1] and positive iteration count")
    loads = {} if loads is None else loads
    if set(loads)-parts.keys():
        raise ValueError("unknown loaded body")
    K, L, C, H, ref, free = operators
    n = len(C)
    U = _array(state["displacement_m"], (n, 3), "restart displacement").copy()
    previous = _array(state["temperature_K"], (n,), "restart temperature")
    if np.any(previous <= 0) or np.any(np.delete(U.ravel(), free)):
        raise ValueError("invalid temperature or restrained displacement")
    partners = {(a, i, q): (b, j) for a, i, q, b, j in state["partners"]}
    F, P, fixed = np.zeros_like(U), np.zeros(n), {}
    placed = np.vstack([_loads(p, F[p["ids"]], P[p["ids"]], fixed, **loads.get(a, {}))
                        for a, p in parts.items()])
    T = previous.copy()
    for i, value in fixed.items():
        T[i] = value
    thermal = np.setdiff1d(np.arange(n), list(fixed))
    A = L + sparse.diags(C/dt)
    trial = {}
    friction = (state, dt, trial) if "anchors" in state else None
    for iteration in range(1, max_iterations+1):
        skins = {}
        for a, p in parts.items():
            i = p["ids"]
            x = placed[i]+U[i] @ p["R"].T
            cells = x[p["cells"]]
            if np.any(np.linalg.det(cells[:, 1:]-cells[:, :1]) <= 0):
                raise ValueError(f"inverted or collapsed cell in {a}")
            skins[a] = follower_contact._skin(p["triangles"], x, T[i])
        contact, _ = follower_contact._step(skins, search, {k:v[0] for k,v in partners.items()},
                                            friction=friction)
        R = K @ U.ravel() - H @ (T-ref) - np.vstack([
            (F[p["ids"]]+skins[a]["forces"]) @ p["R"] for a,p in parts.items()]).ravel()
        Q = C*(T-previous)/dt + L @ T - P - np.concatenate([s["power"] for s in skins.values()])
        err = float(np.max(abs(R[free]), initial=0.))
        flux = float(np.max(abs(Q[thermal]), initial=0.))
        if err <= tolerance_N and flux <= tolerance_W:
            break
        if iteration < max_iterations:
            J, G = _tangents(contact["samples"], parts, skins, search, n)
            dT = _correction(A+G, -Q, thermal)
            dU = _correction(K+J, H @ dT-R, free)
            U += relaxation*dU.reshape(-1, 3)
            T += relaxation*dT
    else:
        raise ValueError(f"unresolved follower equilibrium after {iteration} searches, {err} N, {flux} W")
    Q[thermal] = R[free] = 0.
    rows = {a:_report(p, U, T, previous, placed, F, P, R.reshape(-1, 3), Q,
                      contact["bodies"][a], dt) for a,p in parts.items()}
    active = []
    for s in contact["samples"]:
        key = s["source"], s["face"], s["quadrature"]
        partner = s["target"], s.get("target_face")
        s["changed_partner"] = key in partners and partners[key] != partner
        active.append([*key, *partner])
    end = state["time_s"]+dt
    if not 0 <= state["time_s"] < end < np.inf:
        raise ValueError("time step lost or invalid restart clock")
    return (dict(time_s=end, bodies=rows, contact=contact, iterations=iteration,
                 residual_N=err, residual_W=flux),
            dict(time_s=end, displacement_m=U.tolist(), temperature_K=T.tolist(), partners=active, **trial))


def _pose(load):
    shift = _array(load.get("translation_m", (0.,)*3), (3,), "translation_m")
    rotation = load.get("rotation")
    R = np.eye(3) if rotation is None else _array(rotation, (3,3), "rotation")
    if np.linalg.det(R) <= 0 or np.max(abs(R.T @ R-np.eye(3))) > 1e-12:
        raise ValueError("give a proper orthogonal rotation")
    return dict(rotation=R.tolist(), translation_m=shift.tolist())


def _sites(row):
    return [[s["source"], s["face"], s["quadrature"], s["target"], s.get("target_face"),
             bool(s.get("gap_m", np.inf) <= 0), s["area_m2"]] for s in row["contact"]["samples"]]


def _changes(previous, current):
    old = {tuple(p[:3]):p[3:] for p in previous}
    events = []
    for a,i,q,b,j,closed,area in current:
        body,face,active,weight = old[a,i,q]
        if (b,j,closed) != (body,face,active):
            events.append(dict(source=a, face=i, quadrature=q, before=[body,face,active],
                after=[b,j,closed], entered_m2=area if closed and (not active or body!=b) else 0.,
                left_m2=weight if active and (not closed or body!=b) else 0.))
    return events


def _travel(parts, search, state, operators, controls, history, *, dt_s, scans,
            event_s, loads=None, max_trials=1000, stream=False, cursor=None):
    """Advance accepted pieces only. Trials always start from the last accepted fields."""
    from scipy.spatial.transform import Rotation
    _positive(event_s, "event_s")
    _positive(dt_s, "dt_s")
    if (type(scans) is not int or scans < 1 or type(max_trials) is not int
            or max_trials < scans or "poses" not in state or "sites" not in state):
        raise ValueError("travel needs a seated step with track_motion and 1 <= scans <= max_trials")
    loads = loads or {}
    if set(loads)-parts.keys():
        raise ValueError("unknown loaded body")
    start = state["time_s"] if cursor is None else cursor["start_s"]
    poses = state["poses"] if cursor is None else cursor["poses"]
    paths = {}
    for name in parts:
        first, last = _pose(poses[name]), _pose(loads.get(name, {}))
        R = np.array(first["rotation"])
        omega = Rotation.from_matrix(np.array(last["rotation"]) @ R.T).as_rotvec()
        paths[name] = (R, omega, np.array(first["translation_m"]), np.array(last["translation_m"]))
    trials = 0 if cursor is None else cursor["trials"]
    for index in range(1 if cursor is None else cursor["scan"], scans+1):
        pending = [index/scans] if cursor is None else list(cursor["pending"])
        cursor = None
        while pending:
            trials += 1
            if trials > max_trials:
                raise ValueError("travel max_trials exhausted, inspect switching or increase budget")
            f = pending.pop()
            current = {}
            for name, (R, omega, x, y) in paths.items():
                current[name] = dict(loads.get(name, {}), translation_m=(1-f)*x+f*y,
                                     rotation=Rotation.from_rotvec(f*omega).as_matrix() @ R)
            dt = (start+dt_s*f)-state["time_s"]
            row, trial = _advance(parts, search, state, operators, dt_s=dt,
                                  loads=loads if f == 1 else current, **controls)
            trial["sites"] = _sites(row)
            events = _changes(state["sites"], trial["sites"])
            if events and dt > event_s:
                pending.extend([f, f-.5*dt/dt_s])
                continue
            row["travel"] = dict(fraction=f, dt_s=dt, events=events, trials=trials)
            state = trial
            history.append(row)
            if stream and f < 1:
                state["poses"] = {name:_pose(load) for name,load in current.items()}
                if not pending:
                    index += 1
                    pending = [index/scans]
                return state, dict(start_s=start,poses=poses,trials=trials,
                                   scan=index,pending=pending)
    return state, None


def _digest(geometry, bodies, pairs, controls, track_motion):
    model = [geometry, bodies, pairs, controls] + ([True] if track_motion else [])
    return hashlib.sha256(json.dumps(model, sort_keys=True, allow_nan=False).encode()).hexdigest()


def solve(*, geometry, bodies, pairs, steps, restart=None, controls=None, release=None,
          track_motion=False, coupled_pulse=None):
    """Use cad_shared.prepare output or a frame and a mapping of named MSH body records."""
    return _solve(geometry=geometry,bodies=bodies,pairs=pairs,steps=steps,restart=restart,
                  controls=controls,release=release,track_motion=track_motion,
                  coupled_pulse=coupled_pulse)


def _advance_piece(*, geometry, bodies, pairs, steps, cursor, restart=None, controls=None,
                   track_motion=True):
    """One tracked step, keeping the original interpolation and remaining scan stack."""
    if track_motion is not True or len(steps)!=1:
        raise ValueError("follower_stream needs one tracked command")
    return _solve(geometry=geometry,bodies=bodies,pairs=pairs,steps=steps,restart=restart,
                  controls=controls,release=None,track_motion=True,stream=True,cursor=cursor)


def _solve(*, geometry, bodies, pairs, steps, restart, controls, release,
           track_motion, stream=False, cursor=None, coupled_pulse=None):
    frame = geometry["frame"]
    if (not steps or not pairs or set(geometry["bodies"]) != set(bodies)
            or any(not isinstance(a, str) or not a.strip() for a in bodies)):
        raise ValueError("give all bodies, search pairs and at least one step")
    if set(controls or {})-{"max_iterations","tolerance_N","tolerance_W","relaxation"}:
        raise ValueError("unknown iteration control")
    if type(track_motion) is not bool:
        raise ValueError("track_motion must be boolean")
    allowed = {"dt_s", "loads"} | ({"scans", "event_s", "max_trials"} if track_motion else set())
    if any(set(s)-allowed for s in steps):
        raise ValueError("give dt_s and optional loads per step")
    search = follower_contact._search(bodies, pairs, allow_friction=True)
    parts, n = {}, 0
    for a in sorted(bodies):
        data = mesh_project.read_mesh(geometry["bodies"][a]["mesh"])
        if data["frame"] != frame:
            raise ValueError("inconsistent assembly frame")
        if not bodies[a]["skin"] or set(bodies[a]["skin"])-data["faces"].keys():
            raise ValueError(f"missing or unknown skin on {a}")
        for patch in bodies[a]["skin"]:
            if "patches" in geometry and a not in geometry["patches"][patch]["bodies"]:
                raise ValueError("skin owner mismatch")
        p = parts[a] = _body(data, n, **bodies[a])
        n += len(p["x"])
    digest = _digest(geometry, bodies, pairs, controls, track_motion)
    if restart is None:
        restart = dict(time_s=0., temperature_K=np.concatenate([p["T"] for p in parts.values()]),
                       displacement_m=np.zeros((n, 3)), partners=[])
        if any("friction" in pair for pair in pairs):
            restart.update(anchors=[], cumulative_slip_J=0.)
    elif restart["model"] != digest:
        raise ValueError("restart model mismatch")
    elif any("friction" in pair for pair in pairs) and not {"anchors","cumulative_slip_J"} <= restart.keys():
        raise ValueError("missing friction history")
    K, L, H = [sparse.block_diag([p[key] for p in parts.values()], format="csr")
               for key in ("K", "L", "H")]
    operators = (K, L, np.concatenate([p["C"] for p in parts.values()]), H,
                 np.concatenate([np.full(len(p["x"]), p["ref"]) for p in parts.values()]),
                 np.concatenate([p["free"] for p in parts.values()]))
    history = []
    for step in steps:
        if set(step) & {"scans", "event_s", "max_trials"}:
            if not {"scans", "event_s"} <= step.keys():
                raise ValueError("give both scans and event_s")
            restart, cursor = _travel(parts, search, restart, operators, controls or {}, history,
                                      stream=stream, cursor=cursor, **step)
        else:
            row, restart = _advance(parts, search, restart, operators, **step, **(controls or {}))
            history.append(row)
        if track_motion and cursor is None:
            restart["poses"] = {name:_pose((step.get("loads") or {}).get(name, {})) for name in parts}
            restart["sites"] = _sites(history[-1])
    result = dict(frame=frame, history=history, restart=dict(model=digest, **restart))
    audit = {name:p["data"]["boundary_audit"] for name,p in parts.items()
             if "boundary_audit" in p["data"]}
    if audit:
        result["boundary_audit"] = audit
    if stream:
        return result, cursor
    if coupled_pulse is not None:
        if release is not None:
            raise ValueError("choose coupled_pulse or single-body release")
        from ._follower_pulse import export
        result["pulse"] = export(parts, bodies, pairs, history[-1], steps[-1], frame, **coupled_pulse)
    if release is not None:
        result["pulse"] = _release(parts, bodies, history[-1], steps[-1], frame, **release)
    return result


def _release(parts, bodies, row, step, frame, *, body, rho_kg_m3, viscous_s, segments,
             observations=None, sparse_modes=None):
    """Remove other bodies and loads instantaneously, retaining elastic restraints."""
    p, spec = parts[body], bodies[body]
    current = row["bodies"][body]
    material = dict(spec["material"])
    if "rho_kg_m3" in material and material["rho_kg_m3"] != rho_kg_m3:
        raise ValueError("release density differs from original body")
    if "elasticity" in material:
        raise ValueError("release requires isotropic elasticity")
    material.update(rho_kg_m3=rho_kg_m3, viscous_s=viscous_s,
                    conductivity_W_mK=spec["conductivity_W_mK"], capacity_J_m3K=spec["capacity_J_m3K"])
    # Move only the stress-free reference. Elastic displacement is initial data.
    shift = (step.get("loads") or {}).get(body,{}).get("translation_m",[0.,0.,0.])
    R = p["R"]
    nodes = p["x"] @ R.T + shift
    elastic = np.asarray(current["displacement_m"]) @ R.T
    # A rotated restraint can only pass to scalar fixed DOFs if its
    # constrained subspace still coincides with a set of assembly axes.
    free = np.zeros(nodes.size,dtype=bool)
    free[p["free"]-3*p["start"]] = True
    constrained = (~free).reshape(-1,3)
    mask = constrained @ (R*R).T
    selected = mask>.5
    if np.any(np.abs((selected[:,:,None].astype(int)-constrained[:,None,:])*R)>1e-12):
        raise ValueError("oblique release restraints require a directional support")
    fixed = np.flatnonzero(selected)
    options = {}
    if sparse_modes is not None:
        options["sparse_modes"] = sparse_modes
    if observations is not None:
        surfaces = [[[body,label],faces] for label,faces in p["data"]["faces"].items()]
        options["readout"] = dict(surfaces=surfaces,observations=observations)
    structure = dict(frame=frame,nodes_m=nodes.tolist(),tetrahedra=p["cells"].tolist(),
                     fixed=fixed.tolist(),materials=[material],material_ids=[0]*len(p["cells"]))
    return dict(structure=structure,initial=dict(relative_m=elastic.tolist()),
                thermal=dict(initial_K=current["temperature_K"],reference_K=spec["reference_K"]),
                segments=segments,**options)
