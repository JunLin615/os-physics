"""Small rotations of rigid carriages on compliant guides, in a common SI frame."""
import numpy as np
from scipy.linalg import eigh


def _numbers(value, shape, label):
    a = np.asarray(value)
    if a.dtype.kind not in "iuf" or a.shape != shape or not np.isfinite(a).all():
        raise ValueError(f"{label} needs finite numbers of shape {shape}")
    return a.astype(float)


def _spec(row, required, optional, label):
    if not isinstance(row, dict) or required - row.keys() or row.keys() - required - optional:
        raise ValueError(f"{label} requires {sorted(required)}, optional {sorted(optional)}")


def _name(key):
    if not isinstance(key, str) or not key.strip() or "/" in key:
        raise ValueError("provide nonempty names without /")
    return key


def _point(centres, i, point):
    """Jacobian from world COM translations and rotation vectors to point motion."""
    x, y, z = point - centres[i]
    J = np.zeros((3, 6*len(centres)))
    J[:, 6*i:6*i+6] = [[1, 0, 0, 0, z, -y],
                       [0, 1, 0, -z, 0, x],
                       [0, 0, 1, y, -x, 0]]
    return J


def _phasor(value, label):
    real, imag = _numbers(value, (2, 3), label)
    return real + 1j*imag


def _harmonic(drive, M, K, C, pads, readings, names, centres, offsets, splits):
    _spec(drive, {"frequency_Hz", "floor_m"}, {"forces"}, "harmonic drive")
    f = float(_numbers(drive["frequency_Hz"], (), "frequency_Hz"))
    if f <= 0:
        raise ValueError("harmonic frequency_Hz must be positive")
    w = 2*np.pi*f
    floor = drive["floor_m"]
    if not isinstance(floor, dict) or set(floor) != {key for i, key, *_ in pads if i == 0}:
        raise ValueError("floor_m must cover every first-stage pad exactly")
    base = {key: _phasor(v, "floor_m") for key, v in floor.items()}
    loads = np.zeros(len(M), complex)
    for load in drive.get("forces", []):
        _spec(load, {"stage", "point_m", "force_N"}, set(), "harmonic force")
        if load["stage"] not in names:
            raise ValueError("unknown harmonic force stage")
        i = names.index(load["stage"])
        point = _numbers(load["point_m"], (3,), "point_m") + offsets[i+1]
        loads += _point(centres, i, point).T @ _phasor(load["force_N"], "force_N")
    rhs = loads.copy()
    for i, key, p, J, k, c in pads:
        if i == 0:
            rhs += J.T @ ((k+1j*w*c)*base[key])
    dynamic = K - w*w*M + 1j*w*C
    # Scale rotations by static stiffness before testing for singular modes.
    scale = np.sqrt(K.diagonal())
    if np.linalg.matrix_rank(dynamic/scale[:, None]/scale, tol=1e-13) < len(K):
        raise ValueError("singular harmonic response, check undamped resonance")
    u = np.linalg.solve(dynamic, rhs)
    source = .5*np.vdot(loads, 1j*w*u).real
    loss = 0.
    output = {name: {} for name in names}
    for i, key, p, J, k, c in pads:
        d = J @ u
        if i == 0:
            d -= base[key]
        force = -(k+1j*w*c)*d
        power = .5*w*w*(c @ abs(d)**2)
        output[names[i]][key] = dict(force_real_N=force.real.tolist(), force_imag_N=force.imag.tolist(),
                                     loss_W=float(power))
        if (i,key) in splits:
            share = splits[i,key]
            output[names[i]][key].update(child_W=float(share*power),
                                         parent_W=float((1-share)*power),
                                         axis_loss_W=(.5*w*w*c*abs(d)**2).tolist())
        loss += power
        if i == 0:
            source += .5*np.vdot(force, 1j*w*base[key]).real
    return dict(frequency_Hz=f, real=readings(u.real, -w*w*u.real),
                imag=readings(u.imag, -w*w*u.imag), pads=output,
                input_W=float(source), loss_W=float(loss), imbalance_W=float(source-loss))


def _history(history, M, K, C, pads, readings, names, centres, travel, frame, F):
    """Integrate linearly interpolated floor motion per interval, including dashpots."""
    from scipy.linalg import expm

    _spec(history, {"times_s", "floor_m"}, {"restart"}, "history")
    times = history["times_s"]
    if not isinstance(times, list) or len(times) < 2:
        raise ValueError("provide two or more times_s")
    t = _numbers(times, (len(times),), "times_s")
    if (np.diff(t) <= 0).any():
        raise ValueError("times_s must increase")
    floor = history["floor_m"]
    keys = {key for i, key, *_ in pads if i == 0}
    if not isinstance(floor, dict) or set(floor) != keys:
        raise ValueError("history floor_m must cover all first-stage pads")
    base = {key: _numbers(v, (len(t), 3), "floor_m") for key, v in floor.items()}
    size = len(M)
    # Augment with the generalized forcing and its slope. Both reset at
    # velocity corners, where physical translation and velocity are continuous.
    A = np.zeros((4*size, 4*size))
    A[:size, size:2*size] = np.eye(size)
    A[size:2*size, :3*size] = np.linalg.solve(M, np.hstack((-K, -C, np.eye(size))))
    A[2*size:3*size, 3*size:] = np.eye(size)
    elastic = np.zeros((len(t), size))
    viscous = np.zeros_like(elastic)
    for i, key, p, J, k, c in pads:
        if not i:
            elastic += (base[key]*k) @ J
            viscous += (base[key]*c) @ J

    def boundary(index):
        return dict(frame=frame, order=names, centres_m=np.array(centres).tolist(),
                    travel_m=travel.tolist(), time_s=float(t[index]),
                    floor_m={key: v[index].tolist() for key, v in base.items()},
                    M=M.tolist(), K=K.tolist(), C=C.tolist(), F=F.tolist(),
                    mounts={key: [p.tolist(), k.tolist(), c.tolist()]
                            for i, key, p, J, k, c in pads if i == 0})

    state = np.zeros(2*size)
    if "restart" in history:
        saved = history["restart"]
        _spec(saved, {"boundary", "state"}, set(), "restart")
        if saved["boundary"] != boundary(0):
            raise ValueError("restart mismatch in clock, supports or stack configuration")
        state = _numbers(saved["state"], (2*size,), "restart state")

    def sample(index):
        # At a floor velocity jump take the incoming acceleration, except at start.
        j = max(0, index-1)
        rhs = elastic[index] + (viscous[j+1]-viscous[j])/(t[j+1]-t[j])
        accel = A[size:2*size, :3*size] @ np.r_[state, rhs]
        return dict(time_s=float(t[index]), **readings(state[:size], accel),
                    velocity_m_rad_s=state[size:].reshape(-1, 6).tolist())

    rows = [sample(0)]
    previous_step = None
    for j, h in enumerate(np.diff(t)):
        if h != previous_step:
            propagate = expm(h*A)[:2*size]
            previous_step = h
        force = elastic[j] + (viscous[j+1]-viscous[j])/h
        slope = (elastic[j+1]-elastic[j])/h
        state = propagate @ np.concatenate((state, force, slope))
        rows.append(sample(j+1))
    return dict(samples=rows, restart=dict(boundary=boundary(-1), state=state.tolist()))


def _engagement(spec, travel, rides):
    """Rail endpoints on the opposite body, relative to pad centre at home."""
    _spec(spec, {"span_m", "length_m"}, set(), "rail")
    lo, hi = _numbers(spec["span_m"], (2,), "span_m")
    length = float(_numbers(spec["length_m"], (), "length_m"))
    if hi <= lo or length <= 0:
        raise ValueError("rail needs increasing span_m and positive pad length_m")
    shift = travel if rides == "child" else -travel
    left = max(-length/2, lo-shift)
    right = min(length/2, hi-shift)
    overlap = max(0., right-left)
    return dict(overlap_m=float(overlap), fraction=float(overlap/length),
                shift_m=float((left+right)/2) if overlap else None)


def _beam(spec, centres, i, offset):
    """Uniform beam with static shape functions and rigid end attachments."""
    _spec(spec, {"root_m", "tip_m", "EA_N", "EI_Nm2", "GJ_Nm2"},
          {"shear_N", "line_mass_kg_m", "rotary_kg_m", "load_N_m", "cuts_m"}, "beam")
    a, b = [_numbers(spec[key], (3,), key)+offset for key in ("root_m", "tip_m")]
    length = np.linalg.norm(b-a)
    ea, ei, gj = [_numbers(spec[key], (), key) for key in ("EA_N", "EI_Nm2", "GJ_Nm2")]
    if min(length, ea, ei, gj) <= 0:
        raise ValueError("beam needs positive length and rigidities")
    axis = (b-a)/length
    axial = np.outer(axis, axis)
    bending = np.eye(3)-axial
    # Subtract the motion due to the mean end rotation. The two remaining
    # transverse components are orthogonal in energy to constant curvature.
    D = _point(centres, i, b) - _point(centres, i-1, a)
    R = np.zeros_like(D)
    x, y, z = b-a
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    for j, sign in ((i-1, -1), (i, 1)):
        block = slice(6*j+3, 6*j+6)
        D[:, block] += cross/2
        R[:, block] = sign*np.eye(3)
    flex = 1.
    if "shear_N" in spec:
        shear = float(_numbers(spec["shear_N"], (), "shear_N"))
        if shear <= 0:
            raise ValueError("use positive effective shear_N")
        flex = 1./(1.+12*ei/(shear*length**2))
    force = (ea/length*axial + flex*12*ei/length**3*bending) @ D
    moment = (gj*axial + ei*bending) @ R/length
    matrix = D.T @ force + R.T @ moment

    consistent = np.zeros_like(matrix)
    line = float(_numbers(spec.get("line_mass_kg_m", 0.), (), "line_mass_kg_m"))
    rotary = float(_numbers(spec.get("rotary_kg_m", 0.), (), "rotary_kg_m"))
    if line < 0 or rotary < 0 or (rotary and not line):
        raise ValueError("use nonnegative beam inertia with positive line mass for rotary inertia")
    cuts = spec.get("cuts_m", [])
    if not isinstance(cuts, list):
        raise ValueError("provide cuts_m as distances along the beam")
    cuts = _numbers(cuts, (len(cuts),), "cuts_m")
    # Decimal endpoint coordinates can round a segmented span down.
    tolerance = 8*np.spacing(max(length, abs(a).max(), abs(b).max()))
    if np.any((cuts < 0) | (cuts > length+tolerance)):
        raise ValueError("cuts_m must lie on the beam from root to tip")
    cuts = np.minimum(cuts, length)
    load = _numbers(spec.get("load_N_m", np.zeros((2,3))), (2,3), "load_N_m")
    external = np.zeros(len(matrix))
    root = _point(centres, i-1, a)
    tip = _point(centres, i, b)
    rotation = np.zeros_like(R)
    rotation[:, 6*i-3:6*i] = np.eye(3)
    polar = bending+2*axial

    def quadrature(start):
        # Integrate the degree-six kinetic energy or the free body
        # between a cut and the tip. W interpolates section rotation.
        for node, weight in zip(nodes, weights):
            t = start/length + (node+1)/2*(1-start/length)
            bow = t*(1-t)
            U = ((1-t)*root + t*tip + bow*(cross @ R)/2
                 + flex*bow*(2*t-1)*(bending @ D))
            W = rotation + t*R + (6*flex*bow/length**2)*(cross @ D)
            yield t, weight*(length-start)/2, U, W, (1-t)*load[0]+t*load[1]

    if line or load.any() or len(cuts):
        nodes, weights = np.polynomial.legendre.leggauss(4)
        for _, w, U, W, density in quadrature(0.):
            consistent += w*(line*(U.T @ U) + rotary*(W.T @ polar @ W))
            external += w*(U.T @ density)

    # Only keep the nonzero rows and columns per element for readout.
    pair = slice(6*i-6, 6*i+6)
    local_K = matrix[pair, pair].copy()
    local_M = consistent[pair, pair].copy()
    local_F = external[pair].copy()

    def read(u, accel=None, loaded=False):
        result = dict(root_m=a.tolist(), tip_m=b.tolist(), relative_rotation_rad=(R @ u).tolist(),
                      **(dict(distributed_mass_kg=float(line*length)) if line else {}),
                      force_on_tip_N=(-force @ u).tolist(),
                      moment_on_tip_Nm=((cross @ force/2-moment) @ u).tolist(),
                      strain_energy_J=float(.5*u[pair] @ local_K @ u[pair]))
        if len(cuts) and accel is not None:
            # accel is absolute acceleration minus gravity for total
            # fields, absolute incremental acceleration for drive fields.
            net = -local_K @ u[pair] - local_M @ accel[pair]
            if loaded:
                net += local_F
            end = net[6:9]
            couple = net[9:12] - np.cross(b-centres[i], end)
            result["sections"] = []
            for distance in cuts:
                shear = end.copy()
                torque = couple + (length-distance)*np.cross(axis, end)
                for t, w, U, W, density in quadrature(distance):
                    applied = -line*(U @ accel)
                    if loaded:
                        applied += density
                    shear -= w*applied
                    torque -= w*((t*length-distance)*np.cross(axis, applied)
                                 - rotary*(polar @ (W @ accel)))
                result["sections"].append(dict(distance_m=float(distance),
                                               force_on_outboard_N=shear.tolist(),
                                               moment_on_outboard_Nm=torque.tolist()))
        return result

    return matrix, read, consistent, external


def _seat(K, F, stops):
    """Solve and check each encountered branch of the normal spring law."""
    active = frozenset(stops)
    visited = set()
    while active not in visited:
        visited.add(active)
        tangent, rhs = K.copy(), F.copy()
        for key, (j, k, gap) in stops.items():
            if key in active:
                rhs -= k*gap*j
            else:
                tangent -= k*np.outer(j, j)
        scale = np.sqrt(np.maximum(tangent.diagonal(), 0))
        if not scale.min() or np.linalg.matrix_rank(tangent/scale[:, None]/scale) < len(F):
            raise ValueError("singular guide after lift-off, check preload and restraint")
        u = np.linalg.solve(tangent, rhs)
        closed = frozenset(key for key, (j, k, gap) in stops.items() if j @ u + gap < 0)
        if closed == active:
            return tangent, rhs, u, len(visited)
        active = closed
    raise ValueError("guide contact branches cycled, equilibrium unresolved")


def _position(stages, travel, gravity, probes, sight, harmonic, history, frame, acceleration, *, moving=False):
    n = len(stages)
    travel = _numbers(travel, (n,), "travel_m")
    offsets = [np.zeros(3)]
    centres, names = [], []
    M = np.zeros((6*n, 6*n))
    K, C = np.zeros_like(M), np.zeros_like(M)
    F = np.zeros(6*n)
    pads = []
    contacts = {}
    splits = {}
    stops = {}
    beams = {}
    beam_K = np.zeros_like(M)
    effective = []
    carried = np.zeros(3)
    for i, stage in enumerate(stages):
        _spec(stage, {"name", "centre_m", "mass_kg", "inertia_kg_m2", "pads"},
              {"axis", "loads", "payloads", "beam"}, "stage")
        name = _name(stage["name"])
        if name in names:
            raise ValueError("duplicate stage name")
        names.append(name)
        axis = _numbers(stage.get("axis", [0]*3), (3,), "axis")
        if ("axis" in stage and abs(np.linalg.norm(axis)-1) > 1e-10
                or "axis" not in stage and travel[i] != 0):
            raise ValueError(f"{name} needs a unit travel axis or zero travel")
        if acceleration[i] and "axis" not in stage:
            raise ValueError("acceleration requires stage axis")
        carried += acceleration[i]*axis
        effective.append(gravity-carried)
        offsets.append(offsets[-1] + travel[i]*axis)
        centres.append(_numbers(stage["centre_m"], (3,), "centre_m") + offsets[-1])
        mass = _numbers(stage["mass_kg"], (), "mass_kg")
        inertia = _numbers(stage["inertia_kg_m2"], (3,), "inertia_kg_m2")
        joint = "beam" in stage and mass == 0 and not inertia.any()
        if not joint and (mass <= 0 or inertia.min() <= 0 or inertia.max()*2 > inertia.sum()):
            raise ValueError(f"{name} needs positive mass and physical principal inertias")
        block = slice(6*i, 6*i+6)
        M[block, block] = np.diag(np.r_[[mass]*3, inertia])
        F[6*i:6*i+3] = mass*effective[i]

    combined = []
    for i, stage in enumerate(stages):
        # Retain the bare carriage COM as the pose origin. Include all
        # translation-rotation couplings of eccentric attached masses.
        block = slice(6*i, 6*i+6)
        total = M[6*i, 6*i]
        moment = total*centres[i]
        for item in stage.get("payloads", []):
            _spec(item, {"centre_m", "mass_kg"}, {"inertia_kg_m2"}, "payload")
            point = _numbers(item["centre_m"], (3,), "centre_m") + offsets[i+1]
            mass = float(_numbers(item["mass_kg"], (), "mass_kg"))
            inertia = _numbers(item.get("inertia_kg_m2", [0]*3), (3,), "inertia_kg_m2")
            if mass <= 0 or inertia.min() < 0 or inertia.max()*2 > inertia.sum():
                raise ValueError("payload requires positive mass and physical principal inertias")
            J = _point(centres, i, point)
            M += mass*(J.T @ J)
            M[block, block] += np.diag(np.r_[np.zeros(3), inertia])
            F += J.T @ (mass*effective[i])
            total += mass
            moment += mass*point
        combined.append(dict(mass_kg=float(total), centre_m=(moment/total).tolist() if total else None))
        for load in stage.get("loads", []):
            _spec(load, {"point_m", "force_N"}, set(), "load")
            point = _numbers(load["point_m"], (3,), "point_m") + offsets[i+1]
            F += _point(centres, i, point).T @ _numbers(load["force_N"], (3,), "force_N")
        if "beam" in stage:
            if not i or "axis" in stage or stage["pads"] != {}:
                raise ValueError("beam segment needs preceding stage, empty pads and no travel axis")
            stiffness, beams[names[i]], distributed, load = _beam(
                stage["beam"], centres, i, offsets[i])
            F += load
            M += distributed
            # Both ends have the same nominal acceleration. A uniform
            # translation gives the consistent gravity load, including couples.
            F += distributed @ np.tile(np.r_[effective[i], np.zeros(3)], n)
            beam_K += stiffness
            K += stiffness
            continue
        if not isinstance(stage["pads"], dict) or not stage["pads"]:
            raise ValueError("each stage needs named guide pads")
        for name, pad in stage["pads"].items():
            _spec(pad, {"point_m", "stiffness_N_m"}, {"rides", "damping_Ns_m", "rail",
                  "child_fraction", "gap_z_m", "sliding", "lock"}, "pad")
            if "lock" in pad and (not moving or "axis" not in stage or axis[2]
                                  or "gap_z_m" not in pad or "sliding" in pad):
                raise ValueError("lock requires horizontal motion, gap_z_m and no sliding law")
            if "sliding" in pad and (not moving or "gap_z_m" not in pad or axis[2]):
                raise ValueError("sliding requires motion, gap_z_m and horizontal travel")
            rides = pad.get("rides", "child")
            if rides not in ("child", "parent"):
                raise ValueError("pad rides must be parent or child")
            point = _numbers(pad["point_m"], (3,), "point_m") + offsets[i+(rides == "child")]
            if "child_fraction" in pad:
                share = float(_numbers(pad["child_fraction"], (), "child_fraction"))
                if not 0 <= share <= 1:
                    raise ValueError("child_fraction must lie in [0,1]")
                splits[i,name] = share
            fraction = 1.
            if "rail" in pad:
                if "axis" not in stage:
                    raise ValueError("rail requires stage axis")
                patch = _engagement(pad["rail"], travel[i], rides)
                contacts[i,name] = patch
                fraction = patch["fraction"]
                if moving:
                    fraction = 1.  # Unscaled reference pad, overlap evolves during motion.
                elif fraction:
                    point += patch["shift_m"]*np.asarray(stage["axis"])
            J = _point(centres, i, point)
            if i:
                J -= _point(centres, i-1, point)
            k = _numbers(pad["stiffness_N_m"], (3,), "stiffness_N_m")
            c = _numbers(pad.get("damping_Ns_m", [0]*3), (3,), "damping_Ns_m")
            if min(k.min(), c.min()) < 0:
                raise ValueError("pad stiffness and damping must be nonnegative")
            k *= fraction
            c *= fraction
            if "gap_z_m" in pad:
                if harmonic or history is not None:
                    raise ValueError("unilateral guides require static snapshots")
                gap = float(_numbers(pad["gap_z_m"], (), "gap_z_m"))
                if gap < 0 or (fraction and not k[2]):
                    raise ValueError("use nonnegative gap and positive normal stiffness")
                if fraction:
                    stops[i, name] = J[2], k[2], gap
            K += J.T @ (k[:, None]*J)
            C += J.T @ (c[:, None]*J)
            pads.append((i, _name(name), point, J, k, c))
        local = K[6*i:6*i+6, 6*i:6*i+6]
        scale = np.sqrt(local.diagonal())
        if scale.min() == 0 or np.linalg.matrix_rank(local/scale[:, None]/scale) < 6:
            raise ValueError(f"underconstrained guide on {names[i]}, check pad axes and spacing")

    points, operators = {}, {}
    for name, probe in probes.items():
        _spec(probe, {"stage", "point_m"}, set(), "probe")
        if probe["stage"] not in names:
            raise ValueError(f"unknown stage on probe {name}")
        i = names.index(probe["stage"])
        p = _numbers(probe["point_m"], (3,), "point_m") + offsets[i+1]
        points[_name(name)] = p
        operators[name] = _point(centres, i, p)

    def readings(u, accel=None):
        motion = {name: J @ u for name, J in operators.items()}
        result = dict(pose_m_rad=u.reshape(n, 6).tolist(),
                      displacement_m={name: d.tolist() for name, d in motion.items()})
        if sight is not None:
            if (not isinstance(sight, list) or len(sight) != 2
                    or any(key not in points for key in sight)):
                raise ValueError("sight needs two named probes")
            a, b = sight
            chord = points[b] - points[a]
            if not np.linalg.norm(chord):
                raise ValueError("coincident sight probes at requested travel")
            result.update(sight_rotation_rad=(np.cross(chord, motion[b]-motion[a]) /
                                              (chord @ chord)).tolist())
        if accel is not None:
            sections = {stage["name"]: dict(sections=beams[stage["name"]](u, accel)["sections"])
                        for stage in stages if stage.get("beam", {}).get("cuts_m")}
            if sections:
                result["beams"] = sections
        return result

    if any(not s["mass_kg"] for s in stages):
        try:
            np.linalg.cholesky(M)
        except np.linalg.LinAlgError:
            raise ValueError("beam joints need distributed line and rotary inertia") from None

    if moving:
        return M, beam_K, F, pads, stops, points, operators
    if stops:
        K, F, u, iterations = _seat(K, F, stops)
    else:
        u = np.linalg.solve(K, F)
    frequencies = eigh(K, M, eigvals_only=True)
    if frequencies.min() <= 0:
        raise ValueError("nonpositive mode, check guide stiffness and scaling")
    reactions = {name: {} for name in names}
    for i, key, p, J, k, c in pads:
        reactions[names[i]][key] = dict(point_m=p.tolist(), relative_m=(J @ u).tolist(),
                                        force_on_child_N=(-k*(J @ u)).tolist())
        if (i, key) in stops:
            j, stiffness, gap = stops[i, key]
            separation = float(j @ u + gap)
            row = reactions[names[i]][key]
            row.update(signed_gap_m=separation, closed=separation < 0)
            row["force_on_child_N"][2] = float(stiffness*max(0., -separation))
        if (i,key) in contacts:
            reactions[names[i]][key]["rail"] = contacts[i,key]
    result = dict(travel_m=travel.tolist(), centres_m=np.array(centres).tolist(),
                  combined=combined,
                  points_m={key: p.tolist() for key, p in points.items()},
                  static=dict(**readings(u), pads=reactions,
                              residual_N_Nm=(K @ u - F).reshape(n, 6).tolist()),
                  natural_Hz=(np.sqrt(frequencies)/(2*np.pi)).tolist(),
                  harmonic=[_harmonic(d, M, K, C, pads, readings, names, centres, offsets, splits)
                            for d in harmonic])
    if beams:
        accel = np.column_stack((-np.asarray(effective), np.zeros((n,3)))).ravel()
        result["static"]["beams"] = {name: read(u, accel, True) for name, read in beams.items()}
    if stops:
        result["contact_iterations"] = iterations
    if acceleration.any():
        result.update(acceleration_m_s2=acceleration.tolist(),
                      effective_gravity_m_s2=np.asarray(effective).tolist())
    if history is not None:
        result["history"] = _history(history, M, K, C, pads, readings, names, centres, travel, frame, F)
    return result


def solve(*, frame, stages, travel_m, gravity_m_s2, probes, sight=None, harmonic=(), history=None,
          acceleration_m_s2=None, motion=None):
    """Compare settled positions, ordered from the grounded guide to the payload."""
    if not isinstance(stages, list) or not stages or not isinstance(probes, dict):
        raise ValueError("provide ordered stages and named probes")
    if not isinstance(travel_m, list) or not travel_m:
        raise ValueError("travel_m needs one or more rows")
    gravity = _numbers(gravity_m_s2, (3,), "gravity_m_s2")
    shape = len(travel_m), len(stages)
    if motion is not None:
        from .stage_motion import advance
        if acceleration_m_s2 is not None or harmonic or history is not None:
            raise ValueError("motion computes its own acceleration and excludes harmonic and history")
        reference = _position(stages, np.zeros(len(stages)), gravity, probes, sight,
                              (), None, frame, np.zeros(len(stages)), moving=True)
        return advance(_name(frame), stages, gravity, probes, sight, reference,
                       _numbers(travel_m, shape, "travel_m"), motion)
    acceleration = (np.zeros(shape) if acceleration_m_s2 is None else
                    _numbers(acceleration_m_s2, shape, "acceleration_m_s2"))
    if acceleration.any() and (history is not None or harmonic):
        raise ValueError("travel acceleration requires static snapshots")
    rows = [_position(stages, row, gravity, probes, sight, harmonic, history, frame, a)
            for row, a in zip(travel_m, acceleration)]
    return dict(frame=_name(frame), order=[stage["name"] for stage in stages], positions=rows)
