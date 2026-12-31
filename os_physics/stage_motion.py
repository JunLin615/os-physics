"""Time-dependent guide kinematics and compliant impacts in a translating stack."""
from copy import deepcopy

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import minimize

from .stage_stack import _beam, _name, _numbers, _point, _seat, _spec


def _geometry(stages, axes, pads):
    """Build affine Jacobians for nominal rail motion and overlap-centre motion."""
    n = len(stages)
    origin = np.zeros((n, 3))
    index = np.array([i for i, *_ in pads])
    home = np.array([p for _, _, p, *_ in pads])
    J = np.array([j for _, _, _, j, *_ in pads])
    slope, shift = np.zeros_like(J), np.zeros_like(J)
    rails = []
    for a, (i, key, *_) in enumerate(pads):
        pad = stages[i]["pads"][key]
        child = pad.get("rides", "child") == "child"
        # Child-riding pads sweep across the parent. Fixed pads traverse
        # the child in reverse. Midpoint changes affect both lever arms.
        local = _point(origin, i, axes[i]) - _point(origin, i, origin[i])
        parent = np.zeros_like(local)
        if i:
            parent = _point(origin, i-1, axes[i]) - _point(origin, i-1, origin[i])
        slope[a] = -parent if child else -local
        shift[a] = local - parent
        if "rail" in pad:
            rail = pad["rail"]
            rails.append((a, i, 1 if child else -1, *rail["span_m"], rail["length_m"]/2))
    riding = np.array([i + (stages[i]["pads"][key].get("rides", "child") == "child")
                       for i, key, *_ in pads])

    axial = {a: axes[i] @ J[a] for a, i, *_ in rails}

    def evaluate(x, v, region=None, state=None, rail_branch=None):
        fraction, rate = np.ones(len(pads)), np.zeros(len(pads))
        mid, speed = np.zeros(len(pads)), np.zeros(len(pads))
        for r, (a, i, sign, lo, hi, half) in enumerate(rails):
            centre, drift = sign*x[i], sign*v[i]
            if state is not None:
                size = J.shape[-1]
                centre += sign*(axial[a] @ state[:size])
                drift += sign*(axial[a] @ state[size:2*size])
            left, right = lo-centre, hi-centre
            if rail_branch is not None:
                # Extend the selected linear overlap law through the
                # endpoint for the directional derivative on this side.
                outside_lo, outside_hi, cut_lo, cut_hi = rail_branch[r]
                if outside_lo or outside_hi:
                    mid[a] = half if outside_lo else -half
                    fraction[a] = 0.
                else:
                    l, u = left if cut_lo else -half, right if cut_hi else half
                    dl, du = -drift if cut_lo else 0., -drift if cut_hi else 0.
                    fraction[a], rate[a] = (u-l)/(2*half), (du-dl)/(2*half)
                    mid[a], speed[a] = (l+u)/2, (dl+du)/2
                continue
            width = min(half, right) - max(-half, left)
            fraction[a] = max(0., width)/(2*half)
            # During integration use the branch inside this subinterval,
            # including the one-sided derivative at each endpoint.
            if state is None and region is not None:
                centre = sign*region[i]
            if centre <= lo-half or centre >= hi+half:
                mid[a] = half if centre <= lo-half else -half
            else:
                dl = -drift if centre < lo+half else 0.
                dr = -drift if centre > hi-half else 0.
                mid[a] = max(-half, left) + width/2
                speed[a] = (dl+dr)/2
                rate[a] = (dr-dl)/(2*half)
        B = J + slope*x[index,None,None] + shift*mid[:,None,None]
        D = slope*v[index,None,None] + shift*speed[:,None,None]
        return B, D, fraction, rate, mid

    def locations(offsets, mid):
        return home + offsets[riding] + mid[:,None]*axes[index]

    return evaluate, locations, rails, axial, shift


def _cuts(path, rails):
    """Split at every overlap kink, even on an excursion between knots."""
    start, end = path.x
    cuts = {end: []}
    for a, i, sign, lo, hi, half in rails:
        for limit, inward in ((lo-half, 1), (lo+half, 0), (hi-half, 0), (hi+half, -1)):
            for root in path.solve(sign*limit, extrapolate=False)[i]:
                if not np.isfinite(root):
                    continue
                # Assign a boundary event to the interval ending there.
                eps = 8*np.spacing(max(abs(start), abs(end)))
                if root <= start+eps:
                    continue
                time = end if root >= end-eps else root
                entries = cuts.setdefault(time, [])
                speed = inward*sign*path(time, 1)[i]
                if speed:
                    entries.append((a, speed))
    return sorted(cuts.items())


def _disk_balance(block, rhs, limits, group, fixed):
    """Balance held accelerations with minimum peak friction disk use."""
    if not len(rhs):
        return rhs
    # At engagement or a terminal event the trial problem may include
    # unloaded pads. Seek a balance without those rows contributing force.
    live = limits > 0
    scaled = block[:, live] * limits[live]
    u, singular, vh = np.linalg.svd(scaled, full_matrices=True)
    rank = np.linalg.matrix_rank(scaled) if singular.size else 0
    if np.linalg.norm(u[:, rank:].T @ rhs) > 1e-10 * np.linalg.norm(rhs):
        if live.all():
            raise ValueError("incompatible planar pad accelerations, check pad migration")
        # An unloaded pad is required. Its nonzero trial reaction triggers
        # release via infinite utilization in the event logic.
        return np.linalg.lstsq(block, rhs, rcond=None)[0]
    reaction = np.zeros_like(rhs)
    if not rank:
        return reaction
    part = vh[:rank].T @ ((u[:, :rank].T @ rhs) / singular[:rank])
    # Standalone components can be separated by other named brakes.
    # Include any sliding component of a partially held pair.
    order = np.argsort(group[live], kind="stable")
    ids, starts = np.unique(group[live][order], return_index=True)
    offset = fixed[ids]

    def grouped(values):
        return np.add.reduceat(values[order], starts, axis=0)

    radii = np.sqrt(grouped(part**2) + offset)
    peak = radii.max()
    # Equal disk use attains the lower bound from least squares.
    if rank < len(part) and np.ptp(radii) > 1e-11 * peak:
        null = vh[rank:].T
        base = part / peak

        def traction(x):
            return base + null @ x[:-1]

        def margin(x):
            return x[-1] - grouped(traction(x)**2) - offset/peak**2

        def jacobian(x):
            grad = -2 * traction(x)[:, None] * null
            return np.column_stack((grouped(grad), np.ones(len(radii))))

        # Epigraph of the maximum squared radius. The null basis keeps
        # every iterate in equilibrium, including for off-centre loads.
        gradient = np.r_[np.zeros(null.shape[1]), 1.]
        # With unequal normal loads the line search can stall. Retry
        # with rescaled objective, checking the original margins.
        for scale in (1., .1, .01):
            result = minimize(lambda x: scale*x[-1], gradient.copy(), jac=lambda x: scale*gradient,
                              constraints=dict(type="ineq", fun=margin, jac=jacobian),
                              method="SLSQP", options=dict(ftol=scale*1e-12))
            if result.success and np.min(margin(result.x)) >= -1e-9:
                break
        else:
            raise ValueError(f"planar pad force distribution unresolved: {result.message}")
        part = traction(result.x) * peak
    reaction[live] = limits[live] * part
    return reaction


def advance(frame, stages, gravity, probes, sight, reference, travel, motion):
    _spec(motion, {"times_s", "velocity_m_s", "max_step_s"}, {"entry_heat_J", "power_W", "wrench_N_Nm", "variation", "spectrum", "perturbation", "restart", "initial", "brake", "brakes", "walls", "thermal", "servos", "deflected_overlap", "controller", "brake_pairs", "pad_brakes"}, "motion")
    count, n = travel.shape
    t = _numbers(motion["times_s"], (count,), "times_s")
    speed = _numbers(motion["velocity_m_s"], travel.shape, "velocity_m_s")
    step = float(_numbers(motion["max_step_s"], (), "max_step_s"))
    if count < 2 or np.any(np.diff(t) <= 0) or step <= 0:
        raise ValueError("motion requires increasing times_s and positive max_step_s")
    for i, stage in enumerate(stages):
        if "axis" not in stage and (travel[:, i].any() or speed[:, i].any()):
            raise ValueError("motion requires an axis for each moving stage")
    if sight is not None and (not isinstance(sight, list) or len(sight) != 2
                              or any(key not in probes for key in sight)):
        raise ValueError("sight needs two named probes")
    names = [s["name"] for s in stages]
    axes = np.array([s.get("axis", [0]*3) for s in stages], float)
    M, beam, F, pads, stops, points, operators = reference
    pads.sort(key=lambda row: row[:2])  # Stable heat coordinates after JSON key sorting.
    size = len(M)
    inverse = np.linalg.inv(M)
    geometry, locations, rails, axial_rows, mid_rows = _geometry(stages, axes, pads)
    feedback = motion.get("deflected_overlap", False)
    if not isinstance(feedback, bool) or (feedback and not rails):
        raise ValueError("deflected_overlap requires a boolean and finite rails when enabled")

    def patch(x, v, y, region=None):
        return geometry(x, v, region, y if feedback else None)

    def margin(a, x, q):
        i, sign, lo, hi, half = bounds[a]
        centre = sign*(x[i] + axial_rows[a] @ q)
        return min(half, hi-centre) - max(-half, lo-centre)

    bounds = {a: values for a, *values in rails}
    k = np.array([row[4] for row in pads])
    c = np.array([row[5] for row in pads])
    keys = [(i, key) for i, key, *_ in pads]
    unilateral = np.array([key in stops for key in keys])
    gap = np.array([stops[key][2] if key in stops else 0. for key in keys])

    sliding = {}
    for a, (i, key) in enumerate(keys):
        pad = stages[i]["pads"][key]
        if "sliding" in pad:
            law = pad["sliding"]
            _spec(law, {"mu", "transition_m_s"}, set(), "sliding")
            mu = float(_numbers(law["mu"], (), "mu"))
            transition = float(_numbers(law["transition_m_s"], (), "transition_m_s"))
            if mu < 0 or transition <= 0:
                raise ValueError("sliding needs nonnegative mu and positive transition_m_s")
            sliding[a] = (i, mu, transition)

    # Grouped guide brakes use the same material-slip and heat coordinates
    # as sliding pads. Each pad has its own local velocity and normal load.
    pad_brakes = motion.get("pad_brakes", {})
    if not isinstance(pad_brakes, dict):
        raise ValueError("pad_brakes needs named groups")
    brake_groups, pad_commands, bank_locks = {}, {}, {}
    for name in sorted(_name(k) for k in pad_brakes):
        law = pad_brakes[name]
        settings = {"lock"} if isinstance(law, dict) and "lock" in law else {"mu", "transition_m_s"}
        _spec(law, {"stage", "pads", "command"} | settings, {"half_capacity_J", "prior_work_J"}, "pad brake")
        on = law["pads"]
        if law["stage"] not in names or not isinstance(on, list) or not on:
            raise ValueError("pad brake needs a stage and nonempty pad list")
        i = names.index(law["stage"])
        command = _numbers(law["command"], (count,), "pad brake command")
        if command.min() < 0 or command.max() > 1:
            raise ValueError("pad brake requires command in [0,1]")
        if "lock" not in law:
            mu = float(_numbers(law["mu"], (), "mu"))
            transition = float(_numbers(law["transition_m_s"], (), "transition_m_s"))
            if mu < 0 or transition <= 0:
                raise ValueError("pad brake requires nonnegative mu and positive transition_m_s")
        members = []
        for key in on:
            if (i, key) not in keys or "axis" not in stages[i] or axes[i, 2]:
                raise ValueError("pad brake needs named pads on a horizontal axis")
            a = keys.index((i, key))
            if not unilateral[a] or a in sliding or a in bank_locks or "lock" in stages[i]["pads"][key]:
                raise ValueError("pad brake needs distinct unilateral pads without sliding or lock")
            members.append(a)
            if "lock" in law:
                bank_locks[a] = law["lock"]
            else:
                sliding[a] = (i, mu, transition)
            pad_commands[a] = command
        brake_groups[name] = i, members, command

    def direction(spec, i):
        if "direction" not in spec:
            return axes[i], 1.
        unit = _numbers(spec["direction"], (3,), "direction")
        if abs(np.linalg.norm(unit)-1) > 1e-10:
            raise ValueError("direction needs a unit vector")
        return unit, unit @ axes[i]

    single = "brake" in motion
    brakes = motion.get("brakes", {})
    if single and "brakes" in motion:
        raise ValueError("use either brake or brakes")
    if single:
        brakes = {"legacy": motion["brake"]}
    if not isinstance(brakes, dict):
        raise ValueError("provide named brakes")
    labels = sorted(_name(key) for key in brakes)
    centres = np.array([stage["centre_m"] for stage in stages])
    indices, rows, limits, kinetic = [], [], [], []
    directions, projection, slopes = [], [], []
    for key in labels:
        brake = brakes[key]
        _spec(brake, {"stage", "point_m", "static_N", "kinetic_N"}, {"direction", "half_capacity_J", "prior_work_J", "thermal_fade"}, "brake")
        if brake["stage"] not in names or "axis" not in stages[names.index(brake["stage"])]:
            raise ValueError("brake needs a named stage with a travel axis")
        b = names.index(brake["stage"])
        limit = float(_numbers(brake["static_N"], (), "static_N"))
        moving = float(_numbers(brake["kinetic_N"], (), "kinetic_N"))
        if not 0 <= moving < limit:
            raise ValueError("brake requires 0 <= kinetic_N < static_N")
        point = _numbers(brake["point_m"], (3,), "point_m")
        unit, scale = direction(brake, b)
        axial = unit @ _point(centres, b, point)
        slope = np.zeros(size)
        if b:
            axial -= unit @ _point(centres, b-1, point)
            # Child-mounted brake sweeps the parent, changing its moment arm.
            slope[6*b-3:6*b] = -np.cross(axes[b], unit)
        slopes.append(slope)
        directions.append(unit)
        projection.append(scale)
        indices.append(b)
        rows.append(axial)
        limits.append(limit)
        kinetic.append(moving)

    # A paired brake has a circular static envelope. Two independent
    # sliding elements share an inscribed square of kinetic capacity.
    disks = {}
    normal_links = {}
    capture_speed = 1e-10  # m/s, project both components together near arrest
    pairs = []
    paired = set()
    raw_pairs = motion.get("brake_pairs", [])
    if not isinstance(raw_pairs, list):
        raise ValueError("brake_pairs needs a list of named brake pairs")
    for spec in raw_pairs:
        pair = spec
        if isinstance(spec, dict):
            _spec(spec, {"disk"}, {"normal"}, "brake pair")
            pair = spec["disk"]
        if (single or not isinstance(pair, list) or len(pair) != 2
                or any(k not in labels for k in pair)):
            raise ValueError("brake_pairs requires two named brakes per pair")
        a, b = (labels.index(k) for k in pair)
        if (a == b or paired.intersection((a, b)) or indices[a] != indices[b]
                or not np.array_equal(brakes[pair[0]]["point_m"], brakes[pair[1]]["point_m"])
                or abs(directions[a] @ directions[b]) > 1e-10
                or limits[a] != limits[b] or kinetic[a] != kinetic[b]):
            raise ValueError("brake_pairs requires disjoint orthogonal brakes at one point "
                             "on one stage with matching capacities")
        pairs.append((a, b))
        paired.update((a, b))
        if isinstance(spec, dict):
            disks[a] = disks[b] = [a, b]
            if "normal" in spec:
                normal = spec["normal"]
                _spec(normal, {"pads", "reference_N"}, set(), "normal")
                ref = float(_numbers(normal["reference_N"], (), "reference_N"))
                names_in = normal["pads"]
                if (ref <= 0 or not isinstance(names_in, list) or not names_in
                        or any((indices[a], k) not in keys for k in names_in)
                        or len(set(names_in)) != len(names_in) or directions[a][2] or directions[b][2]):
                    raise ValueError("normal needs positive reference_N, distinct pads and horizontal axes")
                support = [keys.index((indices[a], k)) for k in names_in]
                if not unilateral[support].all():
                    raise ValueError("normal requires unilateral pads")
                normal_links[a] = support, ref
        else:
            for i in (a, b):
                kinetic[i] /= np.sqrt(2)

    def half_capacity(spec):
        if "half_capacity_J" in spec:
            work = float(_numbers(spec["half_capacity_J"], (), "half_capacity_J"))
            if work <= 0:
                raise ValueError("half_capacity_J must be positive")
            return work

    wear = {a: half_capacity(pad_brakes[name]) for name, (_, members, _) in brake_groups.items()
            if "half_capacity_J" in pad_brakes[name] for a in members}
    prior_pad = {}
    for name, (_, members, _) in brake_groups.items():
        law = pad_brakes[name]
        if "prior_work_J" in law and "half_capacity_J" not in law:
            raise ValueError("prior_work_J requires half_capacity_J")
        if "half_capacity_J" in law:
            values = _numbers(law.get("prior_work_J", [0.]*len(members)),
                              (len(members),), "prior_work_J")
            if np.any(values < 0):
                raise ValueError("negative prior_work_J")
            prior_pad.update(zip(members, values))
    prior = {}
    devices = [[a, b] for a, b in pairs] + [[h] for h in range(len(labels)) if h not in paired]
    fading = []
    for device in devices:
        scales = {half_capacity(brakes[labels[h]]) for h in device}
        if len(scales) != 1:
            raise ValueError("paired brakes require identical half_capacity_J")
        first = brakes[labels[device[0]]]
        if any("prior_work_J" in brakes[labels[h]] for h in device[1:]):
            raise ValueError("give shared prior_work_J on the first brake in the pair")
        if "prior_work_J" in first and None in scales:
            raise ValueError("prior_work_J requires half_capacity_J")
        if None not in scales:
            previous = float(_numbers(first.get("prior_work_J", 0.), (), "prior_work_J"))
            if previous < 0:
                raise ValueError("negative prior_work_J")
            prior[device[0]] = previous
            fading.append((device, scales.pop()))

    def pad_level(a, time, y):
        command = np.interp(time, t, pad_commands[a])
        if a in wear:
            command /= 1 + max(0., prior_pad[a]+y[heat_index[a]])/wear[a]
        return command

    def utilization(load, mode, limits):
        held = mode == 0
        ratio = np.divide(abs(load), limits, out=np.zeros_like(limits), where=held & (limits > 0))
        ratio[held & (limits == 0) & (load != 0)] = np.inf
        for a, b in pairs:
            # Monitor the same disk on both held axes. When both are
            # stationary, release the larger component first.
            if not limits[a]:
                continue
            radius = np.hypot(load[a], load[b])/limits[a]
            if held[a]:
                ratio[a] = radius
            if held[b]:
                ratio[b] = radius
        return ratio

    def release_axis(h, load, mode):
        for a, b in pairs:
            if h in (a, b) and not mode[a] and not mode[b]:
                return a if abs(load[a]) >= abs(load[b]) else b
        return h

    def release(h, load, mode):
        if h in disks:
            mode[disks[h]] = 3.  # vector sliding, direction follows instantaneous slip
        else:
            i = release_axis(h, load, mode)
            mode[i] = -np.sign(load[i])

    # Collinear pads have the same axial slip. The static force split
    # between those pads is indeterminate; share in proportion to capacity.
    brake_count = len(labels)
    groups = {}
    locks = {}
    planar = set()
    cross_sliding = {}
    migration = {}
    for a, (i, key) in enumerate(keys):
        pad = stages[i]["pads"][key]
        if "lock" not in pad and a not in bank_locks:
            continue
        law = bank_locks[a] if a in bank_locks else pad["lock"]
        disk = isinstance(law, dict) and "planar" in law
        if disk and (a not in bank_locks or law["planar"] is not True):
            raise ValueError("planar requires a pad brake group with planar=true")
        options = {"planar"} if disk else {"direction", "cross_sliding"}
        _spec(law, {"static_mu", "kinetic_mu"}, options, "lock")
        static = float(_numbers(law["static_mu"], (), "static_mu"))
        dynamic = float(_numbers(law["kinetic_mu"], (), "kinetic_mu"))
        if not 0 <= dynamic < static:
            raise ValueError("lock requires 0 <= kinetic_mu < static_mu")
        if disk:
            h = len(rows)
            planar.add(a)
            locks[a] = (h, static, dynamic)
            pairs.append((h, h+1))
            paired.update((h, h+1))
            disks[h] = disks[h+1] = [h, h+1]
            for axis, unit in enumerate(np.eye(3)[:2]):
                g = h+axis
                groups[g] = [a]
                migration[g] = True
                directions.append(unit)
                projection.append(unit @ axes[i])
                labels.append((i, key, axis))
                rows.append(unit @ pads[a][3])
                indices.append(i)
                limits.append(0.)
                kinetic.append(0.)
            continue
        unit, scale = direction(law, i)
        if unit[2]:
            raise ValueError("lock direction must be horizontal")
        if "cross_sliding" in law:
            cross = law["cross_sliding"]
            _spec(cross, {"mu", "transition_m_s"}, set(), "cross_sliding")
            mu = float(_numbers(cross["mu"], (), "mu"))
            transition = float(_numbers(cross["transition_m_s"], (), "transition_m_s"))
            if not 0 <= mu <= dynamic or transition <= 0:
                raise ValueError("cross_sliding needs 0 <= mu <= kinetic_mu and positive transition_m_s")
            cross_sliding[a] = (i, np.array([unit[1], -unit[0], 0.]), mu, transition)
        axial = unit @ pads[a][3]
        # Equal rows also need identical migration to stay collinear.
        track = None if not np.cross(unit, axes[i]).any() else (pad.get("rides", "child"), pad.get("rail"))
        if feedback and track and a in axial_rows:
            track += (tuple(axial_rows[a]),)
        h = next((h for h in groups if np.array_equal(rows[h], axial) and migration[h] == track),
                 len(rows))
        if h == len(rows):
            migration[h] = track
            directions.append(unit)
            projection.append(scale)
            labels.append((i, key))
            rows.append(axial)
            indices.append(i)
            limits.append(0.)
            kinetic.append(0.)
            groups[h] = []
        groups[h].append(a)
        locks[a] = (h, static, dynamic)

    if labels:
        capacity_group = np.arange(len(labels))
        for a, b in pairs:
            capacity_group[b] = a
        second_axis = np.zeros(len(labels), dtype=bool)
        for a in planar:
            second_axis[locks[a][0]+1] = True
        home_rows = np.array(rows)
        projection = np.array(projection)
        base_limits, base_kinetic = np.array(limits), np.array(kinetic)
        moving_rows = [h for h in groups if migration[h] is not None]
        slopes = np.array(slopes).reshape(brake_count, size)

    def constraints(x, v, B=None, D=None, y=None):
        A = home_rows.copy()
        derivative = np.zeros_like(A)
        if brake_count:
            A[:brake_count] += slopes*x[indices[:brake_count], None]
            derivative[:brake_count] = slopes*v[indices[:brake_count], None]
        if moving_rows:
            if B is None:
                B, D, *_ = patch(x, v, y)
            for h in moving_rows:
                a = groups[h][0]
                A[h] = directions[h] @ B[a]
                derivative[h] = directions[h] @ D[a]
        return A, derivative, projection*v[indices]

    def mobility_for(A):
        if not planar and np.linalg.matrix_rank(A) < len(A):
            raise ValueError("brakes and lock lines require independent axial or directional constraints")
        return A @ inverse @ A.T

    if labels:
        initial_mobility = mobility_for(constraints(travel[0], speed[0])[0])
        varying = bool(moving_rows or slopes.any())

    def reactions(free, mobility, velocity, mode, limits, kinetic, report, reference):
        def balance(held, reaction):
            block = mobility[np.ix_(held, held)]
            rhs = -(free + mobility @ reaction)[held]
            if not planar:
                return np.linalg.solve(block, rhs)
            used = np.divide(reaction, limits, out=np.zeros_like(reaction), where=limits > 0)
            fixed = np.bincount(capacity_group, weights=used**2, minlength=len(labels))
            return _disk_balance(block, rhs, limits[held], capacity_group[held], fixed)

        choose = mode is None
        if choose:
            mode = np.where(abs(velocity) > 1e-12, np.sign(velocity), 0.)
            for a, b in pairs:
                if a in disks:
                    mode[[a, b]] = 3. if np.hypot(velocity[a], velocity[b]) > capture_speed else 0.
            mode[limits == 0] = 2.  # unengaged
        while True:
            held = mode == 0
            reaction = -kinetic*np.where(mode == 2, 0., mode)
            for a, b in pairs:
                if mode[a] == 3:
                    slip = velocity[[a, b]]
                    # Linearize the unit vector analytically. A trial can
                    # easily dwarf the tiny capture radius near arrest.
                    if reference is None:
                        direction = slip/max(capture_speed, np.hypot(*slip))
                    else:
                        base = reference[[a, b]]
                        speed = np.linalg.norm(base)
                        direction = slip/max(capture_speed, speed)
                        if speed > capture_speed:
                            direction -= (base/speed)*((base/speed) @ ((slip-base)/speed))
                    reaction[[a, b]] = -kinetic[a]*direction
            reaction[held] = balance(held, reaction)
            ratio = utilization(reaction, mode, limits)
            if not choose or ratio.max() <= 1:
                break
            # Release the most overloaded lock, then redistribute.
            release(ratio.argmax(), reaction, mode)
        # Force needed to capture each moving brake with all current
        # locks preserved (diagonal of the reduced mobility).
        demand = reaction.copy()
        if planar and report:
            # A redundant locked set has no invertible Schur complement.
            # Recompute each standalone capture with the other sliding
            # reactions fixed, using the same static sharing convention.
            for h in range(brake_count):
                if held[h] or not limits[h] or (h in disks and disks[h][0] != h):
                    continue
                selected = disks.get(h, [h])
                trial = held.copy()
                trial[selected] = True
                loads = reaction.copy()
                loads[trial] = 0.
                loads[trial] = balance(trial, loads)
                demand[selected] = loads[selected]
        if not planar and not held.all():
            block = mobility[np.ix_(held, held)]
            cross = mobility[held][:, ~held]
            reduced = mobility[~held][:, ~held] - cross.T @ np.linalg.solve(block, cross)
            demand[~held] -= (free + mobility @ reaction)[~held]/reduced.diagonal()
        return reaction, demand, mode, ratio

    walls = {}
    if not isinstance(motion.get("walls", {}), dict):
        raise ValueError("provide named walls")
    for key, wall in sorted(motion.get("walls", {}).items()):
        _spec(wall, {"stage", "point_m", "sign", "gap_m", "stiffness_N_m", "damping_Ns_m"},
              set(), "wall")
        if wall["stage"] not in names or "axis" not in stages[names.index(wall["stage"])]:
            raise ValueError("wall needs a named stage with a travel axis")
        i = names.index(wall["stage"])
        sign, clearance, spring, damping = (float(_numbers(wall[f], (), f)) for f in
                                           ("sign", "gap_m", "stiffness_N_m", "damping_Ns_m"))
        if abs(sign) != 1 or clearance < 0 or spring <= 0 or damping < 0:
            raise ValueError("wall needs sign ±1, positive stiffness and nonnegative gap and damping")
        point = _numbers(wall["point_m"], (3,), "point_m")
        centres = np.array([stage["centre_m"] for stage in stages])
        jac = sign*axes[i] @ _point(centres, i, point)
        if i:
            jac -= sign*axes[i] @ _point(centres, i-1, point)
        walls[key] = i, sign, jac, clearance, spring, damping

    baths, zones, tracks = {}, {}, {}
    if "thermal" in motion:
        th = motion["thermal"]
        _spec(th, {"capacity_J_K", "initial_K"}, {"baths", "brake_zones", "brake_tracks"}, "thermal")
        capacity = float(_numbers(th["capacity_J_K"], (), "capacity_J_K"))
        initial = float(_numbers(th["initial_K"], (), "initial_K"))
        if min(capacity, initial) <= 0:
            raise ValueError("thermal requires positive capacity and absolute temperature")

        raw = th.get("baths", {})
        if not isinstance(raw, dict) or any(not isinstance(k, str) or not k for k in raw):
            raise ValueError("give named thermal baths")
        for key in sorted(raw):
            spec = raw[key]
            _spec(spec, {"temperature_K", "conductance_W_K"}, set(), "bath")
            temp = float(_numbers(spec["temperature_K"], (), "temperature_K"))
            conductance = float(_numbers(spec["conductance_W_K"], (), "conductance_W_K"))
            if min(temp, conductance) <= 0:
                raise ValueError("use positive bath temperatures and conductances")
            baths[key] = (temp, conductance)

        raw = th.get("brake_zones", {})
        if not isinstance(raw, dict):
            raise ValueError("brake_zones requires named nodes")
        shares = {}
        for key in sorted(_name(k) for k in raw):
            spec = raw[key]
            _spec(spec, {"capacity_J_K", "initial_K", "conductance_W_K"},
                  {"brakes", "pad_brakes"}, "brake zone")
            cap, temp, link = (float(_numbers(spec[k], (), k)) for k in
                               ("capacity_J_K", "initial_K", "conductance_W_K"))
            if min(cap, temp) <= 0 or link < 0:
                raise ValueError("invalid brake zone capacity, temperature or conductance")
            sources = []
            for kind, known in (("brakes", brakes), ("pad_brakes", brake_groups)):
                fractions = spec.get(kind, {})
                if not isinstance(fractions, dict) or fractions.keys() - known.keys():
                    raise ValueError("unknown brake zone source")
                for name in sorted(fractions):
                    share = float(_numbers(fractions[name], (), "brake heat fraction"))
                    token = kind, name
                    shares[token] = shares.get(token, 0.) + share
                    if share < 0 or shares[token] > 1:
                        raise ValueError("brake heat fractions must be nonnegative and total at most one")
                    sources.append((kind, name, share))
            zones[key] = cap, temp, link, sources

        raw = th.get("brake_tracks", {})
        if not isinstance(raw, dict):
            raise ValueError("brake_tracks requires named solids")
        if raw:
            from .stage_tracks import Track
            assigned = set()
            for key in sorted(_name(k) for k in raw):
                track = Track(raw[key], labels[:brake_count], pairs[:len(raw_pairs)], shares)
                if assigned.intersection(track.indices):
                    raise ValueError("each brake can sweep only one track")
                assigned.update(track.indices)
                tracks[key] = track

    thermal_fade = []
    for device in devices:
        laws = [brakes[labels[h]].get("thermal_fade") for h in device]
        if any(law != laws[0] for law in laws):
            raise ValueError("paired brakes need identical thermal_fade")
        if laws[0] is not None:
            law = laws[0]
            _spec(law, {"zone", "reference_K", "half_rise_K"}, set(), "thermal_fade")
            datum, half = _numbers([law["reference_K"], law["half_rise_K"]], (2,), "thermal_fade")
            if law["zone"] not in zones or min(datum,half) <= 0:
                raise ValueError("thermal_fade requires a known brake zone and positive temperatures")
            thermal_fade.append((device, list(zones).index(law["zone"]), datum, half))

    ports, port_data = {}, {}
    for track in tracks.values():
        if track.elastic is not None and track.elastic.approach is not None:
            h = track.indices[0]
            if set(track.indices).intersection(normal_links):
                raise ValueError("select only one source of brake normal load")
            i = indices[h]
            track.bind(i, np.asarray(brakes[labels[h]]["point_m"]), np.array(directions)[track.indices],
                       centres, axes[i])
            ports.update(dict.fromkeys(track.indices, track))

    servos = {}
    motors = {}
    windings = {}
    raw = motion.get("servos", {})
    if not isinstance(raw, dict):
        raise ValueError("provide named servos")
    for key in sorted(_name(k) for k in raw):
        spec = raw[key]
        _spec(spec, {"stage", "point_m", "kp_N_m", "kd_Ns_m", "limit_N"},
              {"trim_m", "encoder_m_K", "motor"}, "servo")
        if spec["stage"] not in names or "axis" not in stages[names.index(spec["stage"])]:
            raise ValueError("servo needs a named stage with a travel axis")
        i = names.index(spec["stage"])
        point = _numbers(spec["point_m"], (3,), "point_m")
        jac = axes[i] @ _point(centres, i, point)
        if i:
            jac -= axes[i] @ _point(centres, i-1, point)
        kp, kd, limit, trim, bias = (float(_numbers(spec.get(f, 0.), (), f)) for f in
                                     ("kp_N_m", "kd_Ns_m", "limit_N", "trim_m", "encoder_m_K"))
        if kp <= 0 or kd < 0 or limit <= 0:
            raise ValueError("servo needs positive kp_N_m and limit_N, nonnegative kd_Ns_m")
        if "encoder_m_K" in spec and "thermal" not in motion:
            raise ValueError("encoder_m_K needs thermal")
        if "motor" in spec:
            if "thermal" not in motion:
                raise ValueError("motor needs thermal")
            motor = spec["motor"]
            _spec(motor, {"force_N_A", "resistance_ohm"}, {"alpha_K_inv", "idle_W", "winding"}, "motor")
            constant, resistance, alpha, idle = (
                float(_numbers(motor.get(f, 0.), (), f))
                for f in ("force_N_A", "resistance_ohm", "alpha_K_inv", "idle_W"))
            if min(constant, resistance) <= 0 or idle < 0:
                raise ValueError("motor needs positive force_N_A and resistance_ohm, nonnegative idle_W")
            if "winding" in motor:
                node = motor["winding"]
                _spec(node, {"capacity_J_K", "conductance_W_K"}, set(), "winding")
                cap = float(_numbers(node["capacity_J_K"], (), "capacity_J_K"))
                link = float(_numbers(node["conductance_W_K"], (), "conductance_W_K"))
                if cap <= 0 or link < 0:
                    raise ValueError("winding needs positive capacity and nonnegative conductance")
                windings[key] = len(windings), cap, link
            motors[key] = len(motors), constant, resistance, alpha, idle
        servos[key] = i, jac, kp, kd, limit, trim, bias

    sampled = "controller" in motion
    if sampled:
        clock = motion["controller"]
        _spec(clock, {"period_s", "delay_steps"}, {"extra_delay_s"}, "controller")
        period = float(_numbers(clock["period_s"], (), "period_s"))
        delay = clock["delay_steps"]
        if not servos or period <= 0 or type(delay) is not int or delay < 0:
            raise ValueError("controller needs servos, positive period_s and integer delay_steps >= 0")
        lag = float(_numbers(clock.get("extra_delay_s", 0.), (), "extra_delay_s"))
        if not 0 <= lag < period:
            raise ValueError("extra_delay_s must be in [0, period_s)")
        held_force = np.zeros(len(servos))
        epoch = float(t[0])
        tick = 0
        commands = np.zeros((delay+1, len(servos)))

    def request_force(spec, y):
        _, jac, kp, kd, _, trim, bias = spec
        offset = bias*temperature_change(y) if bias else 0.
        error = trim - jac @ y[:size] - offset
        return kp*error - kd*(jac @ y[size:2*size]), offset, error

    def latch():
        nonlocal tick
        if tangent is not None:
            tangent.latch(servos, size, temperature_change, lag)
        commands[:-1] = commands[1:]
        commands[-1] = [request_force(spec, state)[0] for spec in servos.values()]
        if not lag:
            held_force[:] = commands[0]
        tick += 1

    def intervals(path):
        cuts = dict(_cuts(path, [] if feedback else rails))
        if not sampled:
            return sorted(cuts.items()), set()
        start, end = path.x
        # Sample at the regular clock. Deliver the head of the queue
        # separately, possibly from a sample in the preceding path.
        ticks = {}
        previous = start
        index = tick-1
        while True:
            sample_time = epoch + index*period
            times = [(sample_time, "sample")]
            if lag:
                arrival = sample_time + lag
                if not sample_time+4*np.spacing(abs(sample_time)) < arrival < epoch+(index+1)*period:
                    raise ValueError("controller extra_delay_s unresolved")
                times.append((arrival, "deliver"))
            for time, action in times:
                if index < tick and (action == "sample" or time <= start+4*np.spacing(abs(start))):
                    continue
                if time <= previous:
                    raise ValueError("controller period_s unresolved or restart clock mismatch")
                if time > end + 4*np.spacing(abs(end)):
                    return sorted(cuts.items()), ticks
                if abs(time-end) <= 4*np.spacing(abs(end)):
                    time = end
                if time in ticks:
                    raise ValueError("controller extra_delay_s unresolved")
                ticks[time] = action
                cuts.setdefault(time, [])
                previous = time
            index += 1

    powered = "power_W" in motion
    if powered and "thermal" not in motion:
        raise ValueError("power_W requires stage thermal capacity")
    supply = float(_numbers(motion.get("power_W", 0.), (), "power_W"))

    def temperature_change(y):
        if powered or baths or windings or zones or tracks:
            return y[storage]/capacity
        # Insulated: friction integrals duplicate a subset of pad loss.
        heat = sum(y[2*size:heat_end]) + sum(y[wall_start:storage]) + sum(y[-2-brake_count:-2])
        return (heat + sum(y[motor_start:motor_end]))/capacity

    def boundary(j):
        result = dict(frame=frame, stages=deepcopy(stages), gravity_m_s2=gravity.tolist(),
                    pad_order=[list(key) for key in keys],
                    time_s=float(t[j]), travel_m=travel[j].tolist(), velocity_m_s=speed[j].tolist())

        for option in ("brake", "brakes", "walls", "thermal", "servos", "deflected_overlap", "controller", "brake_pairs"):
            if option in motion:
                result[option] = deepcopy(motion[option])
        if brake_groups:
            result["pad_brakes"] = {name: dict(deepcopy(law), command=float(brake_groups[name][2][j]))
                                    for name, law in pad_brakes.items()}
        return result

    def evaluate(time, x, v, state, region=None, mode=None, report=False, load=None, servo_delta=None, branch=None, reference=None):
        q, dq = state[:size], state[size:2*size]
        if feedback and branch is not None:
            B, D, area, rate, mid = geometry(x, v, region, state, branch[first_edge:].reshape(-1, 4))
        else:
            B, D, area, rate, mid = patch(x, v, state, region)
        deformation = B @ q
        separation = deformation[:, 2]+gap
        # During differentiation keep both trials on the same contact
        # branch. Event timing is differentiated separately at the root.
        closed = separation[unilateral] < 0 if branch is None else branch[:len(channels)]
        deformation[unilateral, 2] = np.where(closed, separation[unilateral], 0.)
        sweep = D @ q
        relative = B @ dq + sweep
        # Independent tangential guides. On unilateral normals the dashpot
        # resists only compression, so it cannot exert tensile traction.
        damp = c*relative
        damp[unilateral, 2] = np.where(closed,
                                      np.minimum(damp[unilateral, 2], 0.), 0.)
        force = -area[:, None]*(k*deformation + damp)
        loss = area*np.sum(damp*relative, axis=1)
        energy = .5*np.sum(k*deformation**2, axis=1)
        drive = rate @ energy - np.sum(force*sweep)
        friction = {}
        for a, (i, mu, threshold) in sliding.items():
            # Material velocity excludes migration of the sample point Dq.
            nominal = axes[i, :2]*v[i]
            slip = nominal + B[a, :2] @ dq
            if a in pad_commands:
                mu *= pad_level(a, time, state)
            drag = -mu*force[a, 2]*slip/max(threshold, np.linalg.norm(slip))
            heat = -drag @ slip
            force[a, :2] += drag
            loss[a] += heat
            drive -= drag @ nominal
            friction[a] = (slip, drag, heat)
        # Give the regularized cross-axis traction first claim on each
        # friction disk. Only the remaining chord resists the locking DOF.
        available = locks.copy()
        for a in bank_locks:
            h, static, dynamic = locks[a]
            level = pad_level(a, time, state)
            available[a] = h, static*level, dynamic*level
        cross_loads = {}
        for a, (i, unit, mu, threshold) in cross_sliding.items():
            nominal = (unit @ axes[i])*v[i]
            slip = nominal + unit @ (B[a] @ dq)
            if a in bank_locks:
                mu *= pad_level(a, time, state)
            ratio = -mu*np.clip(slip/threshold, -1., 1.)
            drag = ratio*force[a, 2]
            force[a] += drag*unit
            drive -= drag*nominal
            h, static, dynamic = available[a]
            available[a] = (h, np.sqrt(static**2-ratio**2), np.sqrt(dynamic**2-ratio**2))
            cross_loads[a] = (slip, drag)
        net = F - beam @ q + B.reshape(-1, size).T @ force.ravel()
        if load is not None:
            net += load
        contacts = {}
        potential = area @ energy
        for index, (key, (i, sign, jac, clearance, spring, damping)) in enumerate(walls.items()):
            depth = sign*x[i] + jac @ q - clearance
            closing = sign*v[i] + jac @ dq
            touching = depth > 0 if branch is None else branch[len(channels)+index]
            viscous = damping*max(0., closing) if touching else 0.
            load = spring*depth + viscous if touching else 0.
            net -= load*jac
            drive += load*sign*v[i]
            potential += .5*spring*max(0., depth)**2
            contacts[key] = dict(signed_gap_m=float(-depth), force_N=float(-sign*load),
                                 loss_W=float(viscous*closing), loss_J=float(state[wall_start+index]))
        # The command follows the nominal axis, so only the perturbation
        # and the encoder offset remain in the tracking error. Apply the
        # feedback before solving for constrained reactions.
        control = {}
        for a, (key, (i, jac, kp, kd, limit, trim, bias)) in enumerate(servos.items()):
            instantaneous, offset, error = request_force(servos[key], state)
            displacement, velocity = jac @ q, jac @ dq
            request = held_force[a] if sampled else instantaneous
            if servo_delta is not None:
                request += servo_delta[a]
            applied = max(-limit, min(request, limit))
            net += jac*applied
            control[key] = dict(position_m=float(x[i]+displacement), error_m=float(error),
                                encoder_bias_m=float(offset), force_N=float(applied),
                                saturated=bool(abs(request) > limit), power_W=float(applied*velocity),
                                work_J=float(state[servo_start+a]))
            if sampled:
                control[key].update(held_request_N=float(request), instantaneous_request_N=float(instantaneous))
            if key in motors:
                index, constant, resistance, alpha, idle = motors[key]
                current = applied/constant
                rise = temperature_change(state)
                if key in windings:
                    node, cap, link = windings[key]
                    stored = state[motor_end+node]
                    flow = link*(stored/cap-rise)
                    rise = stored/cap
                    control[key].update(winding_K=float(initial+rise), winding_stored_J=float(stored),
                                        to_stage_W=float(flow))
                winding = resistance*(1+alpha*rise)
                if winding <= 0:
                    raise ValueError("motor resistance out of range, check alpha_K_inv and temperature")
                control[key].update(current_A=float(current), resistance_ohm=float(winding),
                                    loss_W=float(idle + winding*current**2),
                                    loss_J=float(state[motor_start+index]))
        info = {}
        if labels:
            A, derivative, nominal = constraints(x, v, B, D)
            velocity = nominal + A @ dq
            mobility = mobility_for(A) if varying else initial_mobility
            # Nominal acceleration cancels inertial forcing. Material
            # slip excludes migration, its derivative includes A_dot dq.
            limits, kinetic = base_limits.copy(), base_kinetic.copy()
            for a, (h, static, dynamic) in available.items():
                slots = disks[h] if a in planar else h
                limits[slots] += static*force[a, 2]
                kinetic[slots] += dynamic*force[a, 2]
            for track in tracks.values():
                if track.indices[0] in ports:
                    data, normal = track.port(state[track.section], x, q, dq)
                    port_data[track] = data
                    net += normal
                    factor = data[3]*data[-1]["elastic"]["normal_N"]/track.elastic.load
                else:
                    factor = track.contact(state[track.section])[3]
                limits[track.indices] *= factor
                kinetic[track.indices] *= factor
            for device, node, datum, half in thermal_fade:
                cap, temp, *_ = zone_properties[node]
                local = temp + state[zone_start+node]/cap
                factor = 1/(1 + max(0., local-datum)/half)
                limits[device] *= factor
                kinetic[device] *= factor
            for device, scale in fading:
                dissipated = prior[device[0]] + sum(state[-2-brake_count+h] for h in device)
                factor = 1/(1 + max(0., dissipated)/scale)
                limits[device] *= factor
                kinetic[device] *= factor
            for h, (support, ref) in normal_links.items():
                multiplier = sum(force[support, 2])/ref
                limits[disks[h]] *= multiplier
                kinetic[disks[h]] *= multiplier
            free = A @ inverse @ net + derivative @ dq
            reaction, demand, modes, ratio = reactions(free, mobility, velocity, mode, limits, kinetic, report, reference)
            net += A.T @ reaction
            drive -= reaction @ nominal
            for h, key in enumerate(labels):
                info[key] = dict(_mode=modes[h], _limit=limits[h], _ratio=ratio[h],
                                 force_N=float(reaction[h]), hold_required_N=float(demand[h]),
                                 sticking=not modes[h], slip_m_s=float(velocity[h]),
                                 loss_W=float(-reaction[h]*velocity[h] if modes[h] else 0.),
                                 loss_J=float(state[-2-brake_count+h]) if h < brake_count else None)
            for a, (h, static, dynamic) in available.items():
                if a in planar:
                    slip = velocity[disks[h]]
                    drag = reaction[disks[h]]
                    heat = -drag @ slip if modes[h] else 0.
                    force[a, :2] += drag
                    loss[a] += heat
                    friction[a] = (slip, drag, heat, static, dynamic)
                    continue
                if modes[h]:
                    drag = -dynamic*force[a, 2]*modes[h] if modes[h] != 2 else 0.
                else:
                    drag = reaction[h]*static*force[a, 2]/limits[h] if limits[h] else 0.
                force[a] += directions[h]*drag
                heat = -drag*velocity[h] if modes[h] else 0.
                cross_speed, cross_force = cross_loads.get(a, (0., 0.))
                heat -= cross_speed*cross_force
                loss[a] += heat
                friction[a] = (velocity[h], drag, heat, static, dynamic, cross_speed, cross_force)
        return net, force, loss, drive, potential, separation, relative, area, mid, control, friction, contacts, info

    # Extra coordinates accumulate per-pad heat, effective forcing work and
    # geometric work due to sweeping the guide and changing overlap.
    heat_end = 2*size + len(pads)
    heat_index = {a: heat_end+b for b, a in enumerate([*sliding, *locks])}
    wall_start = heat_end+len(heat_index)
    storage = wall_start+len(walls)
    servo_start = storage+len(baths)+int(bool(powered or baths or windings or zones or tracks))
    if powered:
        servo_start += 1
    motor_start = servo_start+len(servos)
    motor_end = motor_start+len(motors)
    zone_properties = list(zones.values())
    zone_start = motor_end+len(windings)
    end = zone_start+len(zones)
    for track in tracks.values():
        track.section = slice(end, end + track.width)
        end += track.width
        if track.indices[0] in ports:
            track.work = end
            end += 1 + int(track.elastic.tangential is not None)
    state = np.zeros(end+2+brake_count)

    for track in tracks.values():
        if track.plastic:
            state[track.section][track.anchor] = track.initial_plastic.ravel()

    def zone_rates(y, info, friction):
        for i, (key, (cap, temp, link, sources)) in enumerate(zones.items()):
            energy = y[zone_start+i]
            local = temp + energy/cap
            conducted = link*(local - (initial + y[storage]/capacity))
            absorbed = sum(f*(info[name]["loss_W"] if kind == "brakes" else
                              sum(friction[a][2] for a in brake_groups[name][1]))
                           for kind, name, f in sources)
            yield key, local, energy, absorbed, conducted

    def exchange(y):
        temperature = initial + y[storage]/capacity
        return {k: float(g*(temperature-temp)) for k, (temp, g) in baths.items()}

    if "restart" in motion:
        saved = motion["restart"]
        _spec(saved, {"boundary", "state"} | ({"controller"} if sampled else set()) |
              ({"variation"} if "variation" in motion else set()), set(), "motion restart")
        if "initial" in motion or saved["boundary"] != boundary(0):
            raise ValueError("motion restart mismatch or conflicting initial state")
        state = _numbers(saved["state"], state.shape, "motion restart state")
    elif "initial" in motion:
        init = motion["initial"]
        fields = ["pose_m_rad", "velocity_m_rad_s"]
        optional = {"commands_N"} if sampled else set()
        if sampled and lag and "commands_N" in init:
            optional.add("held_N")
        if powered:
            optional.update({"stored_J", "winding_J", "zone_J"})
        _spec(init, set(fields), optional, "initial")
        if "stored_J" in init:
            state[storage] = float(_numbers(init["stored_J"], (), "stored_J"))
            if initial + state[storage]/capacity <= 0:
                raise ValueError("nonpositive initial stage temperature")
            state[servo_start-1] = state[storage]
        if "zone_J" in init:
            _spec(init["zone_J"], set(zones), set(), "zone_J")
            for node, (key, (cap, temp, *_)) in enumerate(zones.items()):
                energy = float(_numbers(init["zone_J"][key], (), "zone_J"))
                if temp + energy/cap <= 0:
                    raise ValueError("nonpositive initial brake zone temperature")
                state[zone_start+node] = energy
                state[servo_start-1] += energy
        if "winding_J" in init:
            _spec(init["winding_J"], set(windings), set(), "winding_J")
            for name, (node, cap, _) in windings.items():
                energy = float(_numbers(init["winding_J"][name], (), "winding_J"))
                if initial + energy/cap <= 0:
                    raise ValueError("nonpositive initial winding temperature")
                state[motor_end+node] = energy
                state[servo_start-1] += energy
        state[:2*size] = np.stack([_numbers(init[f], (n, 6), f) for f in fields]).ravel()
    else:
        # Iterate elastic seating with updated local overlap. A prescribed
        # initial state bypasses this solve for unsupported configurations.
        for _iteration in range(80):
            B, _, area, *_ = patch(travel[0], speed[0], state)
            stiffness = beam + np.einsum("aji,aj,ajk->ik", B, k*area[:, None], B)
            active = {keys[a]: (B[a, 2], k[a, 2]*area[a], gap[a])
                      for a in np.flatnonzero(unilateral & (area > 0))}
            for key, (i, sign, jac, clearance, spring, _) in walls.items():
                active[key] = (-jac, spring, clearance-sign*travel[0, i])
                stiffness += spring*np.outer(jac, jac)
            seated = _seat(stiffness, F, active)[2]
            converged = np.allclose(state[:size], seated, atol=1e-14, rtol=1e-10)
            state[:size] = seated
            if not feedback or converged:
                break
        else:
            raise ValueError("deflected_overlap seating unresolved, supply motion.initial")

    if "entry_heat_J" in motion:
        if not powered:
            raise ValueError("entry_heat_J requires power_W and stage thermal capacity")
        energy = float(_numbers(motion["entry_heat_J"], (), "entry_heat_J"))
        state[storage] += energy
        state[servo_start-1] += energy
        if initial + state[storage]/capacity <= 0:
            raise ValueError("nonpositive stage entry temperature")

    # Held applied load starts after static seating. Like travel it may change
    # at a restart boundary. Both the dynamics and effective work use F.
    if "wrench_N_Nm" in motion:
        F = F + _numbers(motion["wrench_N_Nm"], (n, 6), "wrench_N_Nm").ravel()

    tangent = None
    if "variation" in motion:
        from .stage_variation import Variation
        if "restart" in motion and saved["variation"] is None:
            raise ValueError("missing variation restart")
        node = (storage, capacity) if powered or baths or windings or zones or tracks else None
        tangent = Variation(motion["variation"], state, n, node, commands if sampled else None,
                            saved["variation"] if "restart" in motion else None, tracks,
                            {k:(zone_start+i, z[0]) for i,(k,z) in enumerate(zones.items())},
                            {k:(motor_end+i, cap) for k,(i,cap,_) in windings.items()})

    if sampled:
        if "restart" in motion:
            history = saved["controller"]
            _spec(history, {"epoch_s", "tick", "commands_N"} | ({"held_N"} if lag else set()),
                  set(), "controller restart")
            epoch = float(_numbers(history["epoch_s"], (), "epoch_s"))
            tick = history["tick"]
            if (type(tick) is not int or tick < 1 or epoch+(tick-1)*period > t[0]+4*np.spacing(abs(t[0]))
                    or epoch+tick*period <= t[0]):
                raise ValueError("controller restart clock mismatch")
            commands = _numbers(history["commands_N"], commands.shape, "controller commands_N")
            held_force[:] = _numbers(history["held_N"], held_force.shape, "held_N") if lag else commands[0]
        elif "commands_N" in motion.get("initial", {}):
            # State is supplied just after sampling at the initial epoch.
            if tangent is not None:
                raise ValueError("explicit queue requires a separate finite perturbation")
            commands[:] = _numbers(init["commands_N"], commands.shape, "initial commands_N")
            if lag and "held_N" not in init:
                raise ValueError("give held_N with delayed initial commands_N")
            held_force[:] = _numbers(init["held_N"], held_force.shape, "held_N") if lag else commands[0]
            tick = 1
        else:
            latch()

    rail_events = []

    def rail_crossing(a, i, sign, bound, side, edge):
        def event(time, y):
            centre = sign*(path(time)[i] + axial_rows[a] @ y[:size])
            return side*(centre-bound)
        def gradient(time, y):
            normal = side*sign*axial_rows[a]
            speed = side*sign*path(time,1)[i] + normal @ y[size:2*size]
            return normal, speed, dict(stage=names[i], pad=keys[a][1], rail=edge)
        event.gradient = gradient
        return event

    def rate_vector(time, x, v, ddx, y, region, mode, load=None, servo_delta=None, branch=None, reference=None):
        net, _, loss, work, *_, control, friction, contacts, info = evaluate(time, x, v, y, region, mode, load=load, servo_delta=servo_delta, branch=branch, reference=reference)
        acceleration = np.zeros((n, 6))
        acceleration[:, :3] = np.cumsum(ddx[:, None]*axes, axis=0)
        inertia = M @ acceleration.ravel()
        external = F - inertia
        if load is not None:
            external = external + load
        dq = y[size:2*size]
        net -= inertia
        heat = [values[2] for values in friction.values()]
        heat.extend(w["loss_W"] for w in contacts.values())
        brake_heat = [info[k]["loss_W"] for k in labels[:brake_count]]
        motor_heat = [control[k]["loss_W"] for k in motors]
        coil_power = [control[k]["loss_W"]-control[k]["to_stage_W"] for k in windings]
        if powered or baths or windings or zones or tracks:
            # Pad loss already includes the friction channels.
            power = sum(loss) + sum(w["loss_W"] for w in contacts.values())
            power += sum(brake_heat) + sum(control[k].get("to_stage_W", control[k]["loss_W"])
                                           for k in motors)
            out = list(exchange(y).values())
            local_power = [absorbed-flow for *_, absorbed, flow in zone_rates(y, info, friction)]
            track_rates = [track.rates(y[track.section], initial+y[storage]/capacity, info,
                                       data=port_data.get(track))
                           for track in tracks.values()]
            power += sum(port_data[track][-1]["elastic"]["plastic_W"]
                         for track in tracks.values() if track.plastic)
            power -= sum(net for _, net in track_rates)
            heat.extend([power+supply-sum(out)-sum(local_power), *out])
            if powered:
                heat.append(supply)
        heat.extend(item["power_W"] for item in control.values())
        heat.extend(motor_heat)
        heat.extend(coil_power)
        if zones:
            heat.extend(local_power)
        if tracks:
            for track, (rates, _) in zip(tracks.values(), track_rates):
                heat.extend(rates)
                if track in port_data:
                    face = port_data[track][-1]["elastic"]
                    heat.append(face["work_W"])
                    if track.elastic.tangential is not None:
                        heat.append(face["tangential_work_W"])
        heat.extend(brake_heat)
        return np.concatenate((dq, inverse @ net, loss, heat, [external @ dq, work]))

    # A beam has no relative travel axis. Both ends share the translation
    # of the parent, so the force and couple operators are constant.
    beam_reads = {names[i]: _beam(stage["beam"], centres, i, np.zeros(3))[1]
                  for i,stage in enumerate(stages) if "beam" in stage}

    beam_cuts = {stage["name"]: beam_reads[stage["name"]] for stage in stages
                 if stage.get("beam",{}).get("cuts_m")}

    def describe(delta, acceleration=None):
        if not np.isfinite(delta).all() or (acceleration is not None and not np.isfinite(acceleration).all()):
            raise ValueError("nonfinite perturbation response")
        record = dict(pose_m_rad=delta[:size].reshape(-1,6).tolist(),
                      velocity_m_rad_s=delta[size:2*size].reshape(-1,6).tolist(),
                      probes={k:dict(relative_m=(op @ delta[:size]).tolist())
                              for k,op in operators.items()})
        if beam_reads:
            # Only linear observables admit separate real/imaginary reads.
            record["beams"] = {
                name: {key: value for key,value in read(delta[:size], acceleration).items()
                       if key in ("force_on_tip_N", "moment_on_tip_Nm", "relative_rotation_rad", "sections")}
                for name,read in beam_reads.items()}
        if acceleration is not None:
            record["absolute_m_s2_rad_s2"] = acceleration.reshape(-1,6).tolist()
            for k, op in operators.items():
                record["probes"][k]["absolute_m_s2"] = (op @ acceleration).tolist()
        if "thermal" in motion:
            record.update(temperature_K=float(temperature_change(delta)))
        if tracks:
            record["brake_tracks"] = {}
            for key, track in tracks.items():
                local = delta[track.section]
                temp = local[3:track.energy_end]/track.capacity
                field = dict(temperature_K=temp.reshape(track.shape).tolist(),
                             centre_m=local[:2].tolist())
                if track.plastic:
                    field["plastic_m"] = local[track.anchor].reshape(*track.shape[:2],2).tolist()
                record["brake_tracks"][key] = field
        if windings:
            record["winding_K"] = {k:float(delta[motor_end+i]/cap)
                                   for k,(i,cap,_) in windings.items()}
        return record

    def perturbation(j, offsets, info):
        from ._stage_perturbation import response

        lift = motion["perturbation"].get("sampled_at_tick", False)
        if type(lift) is not bool or lift != sampled:
            raise ValueError("use continuous servos or select sampled_at_tick with a controller")
        mode = np.array([info[key]["_mode"] for key in labels])
        explicit = bool(powered or baths or windings or zones or tracks)
        increments = np.zeros_like(state)
        increments[:size] = 1e-10
        increments[size:2*size] = 1e-7
        if explicit:
            increments[storage] = capacity*2.**-16
        elif "thermal" in motion:
            increments[2*size:heat_end] = capacity*2.**-16
            increments[wall_start:storage] = capacity*2.**-16
            increments[motor_start:motor_end] = capacity*2.**-16
            increments[-2-brake_count:-2] = capacity*2.**-16
        if fading:
            for group, scale in fading:
                for h in group:
                    increments[-2-brake_count+h] = scale*1e-6
        for node, cap, _ in windings.values():
            increments[motor_end+node] = cap*2.**-16
        for index, (cap, *_) in enumerate(zones.values()):
            increments[zone_start+index] = cap*2.**-16
        for track in tracks.values():
            local = increments[track.section]
            local[:2] = 1e-10
            local[3:track.energy_end] = track.capacity*2.**-16
            if track.plastic:
                local[track.anchor] = 1e-10

        def rates(y, load=None, heat=0., servo_delta=None):
            rate = rate_vector(t[j],travel[j],speed[j],np.zeros(n),y,None,mode,load,servo_delta)
            if heat:
                if not explicit:
                    raise ValueError("stage_W requires an explicit thermal node, e.g. a bath")
                rate[storage] += heat
            return rate

        controller = None
        if sampled:
            def requests(y):
                return np.array([request_force(spec,y)[0] for spec in servos.values()])
            controller = period, delay, lag, requests, list(servos)
        held_rows = None
        if (mode == 0).any():
            held_rows = constraints(travel[j],speed[j],y=state)[0][mode == 0]
        result = response(motion["perturbation"],state,size,rates,increments,describe,
                          centres+offsets[1:],M,controller,held_rows)
        result["held"] = [key for key in labels if info[key]["sticking"]]
        # Track contact caches belong to the accepted trajectory.
        evaluate(t[j], travel[j], speed[j], state, report=True)
        return result

    channels = np.flatnonzero(unilateral)
    first_edge = len(channels)+len(walls)

    def section_acceleration(j, sep, contacts, info):
        # The commanded frame, dead loads and gravity have zero variation.
        # Differentiate physical net force on the sampled branch, including
        # constrained reactions and any held or harmonic drive.
        x, v = travel[j], speed[j]
        active = list(sep[unilateral] < 0)
        active.extend(c["signed_gap_m"] < 0 for c in contacts.values())
        if feedback:
            for a, i, sign, lo, hi, half in rails:
                centre = sign*(x[i]+axial_rows[a] @ state[:size])
                active.extend([centre <= lo-half, centre >= hi+half,
                               centre < lo+half, centre > hi-half])
        branch = np.asarray(active, dtype=bool)
        mode = np.array([info[key]["_mode"] for key in labels])
        reference = None
        if disks and np.any(mode == 3):
            A, _, nominal = constraints(x, v, y=state)
            reference = nominal + A @ state[size:2*size]
        load = tangent.load(t[j])
        h = tangent.scale

        def force(sign):
            return evaluate(t[j], x, v, state+sign*h*tangent.delta, mode=mode,
                            load=None if load is None else sign*load,
                            servo_delta=None if not sampled else sign*h*tangent.held,
                            branch=branch, reference=reference)[0]

        change = (force(1)-force(-1))/(2*h)
        if ports:
            # The spectrum and thermal readouts use the nominal port cache.
            evaluate(t[j], x, v, state, report=True)
        return inverse @ change

    def sample(j):
        q, dq = state[:size], state[size:2*size]
        net, force, loss, _, energy, sep, rate, area, mid, control, friction, contacts, info = evaluate(t[j], travel[j], speed[j], state, report=True)
        offsets = np.vstack((np.zeros(3), np.cumsum(axes*travel[j,:,None], axis=0)))
        position = locations(offsets, mid)
        reactions = {name: {} for name in names}
        for a, (i, key) in enumerate(keys):
            r = dict(point_m=position[a].tolist() if area[a] else None,
                     fraction=float(area[a]), force_on_child_N=force[a].tolist(),
                     loss_W=float(loss[a]), loss_J=float(state[2*size+a]))
            if unilateral[a]:
                r.update(closed=bool(area[a] and sep[a] < 0),
                         signed_gap_m=float(sep[a]) if area[a] else None,
                         gap_rate_m_s=float(rate[a, 2]) if area[a] else None)
            if a in planar:
                h = locks[a][0]
                slip, drag, heat, static, dynamic = friction[a]
                r["lock"] = dict(sticking=bool(r["closed"] and info[labels[h]]["sticking"]),
                                 static_N=float(force[a, 2]*static), kinetic_N=float(force[a, 2]*dynamic),
                                 friction_xy_N=drag.tolist(), slip_xy_m_s=slip.tolist() if r["closed"] else None,
                                 loss_W=float(heat), loss_J=float(state[heat_index[a]]))
            elif a in locks:
                h = locks[a][0]
                velocity, drag, heat, static, dynamic, cross_speed, cross_force = friction[a]
                r["lock"] = dict(sticking=bool(r["closed"] and static and info[labels[h]]["sticking"]),
                                 static_N=float(force[a, 2]*static), force_N=float(drag),
                                 slip_m_s=float(velocity) if r["closed"] else None,
                                 loss_W=float(heat), loss_J=float(state[heat_index[a]]))
                if a in cross_sliding:
                    vector = drag*directions[h] + cross_force*cross_sliding[a][1]
                    r["lock"].update(kinetic_N=float(force[a, 2]*dynamic),
                                     cross_slip_m_s=float(cross_speed) if r["closed"] else None,
                                     cross_force_N=float(cross_force), friction_xy_N=vector[:2].tolist())
            if a in sliding:
                slip, drag, heat = friction[a]
                r.update(slip_xy_m_s=slip.tolist() if r["closed"] else None,
                         friction_xy_N=drag.tolist(), friction_W=float(heat),
                         friction_J=float(state[heat_index[a]]))
            reactions[names[i]][key] = r
        for a, i, sign, lo, hi, half in rails:
            actual = travel[j, i] + axial_rows[a] @ q
            width = margin(a, travel[j], q)
            reactions[names[i]][keys[a][1]]["rail_audit"] = dict(
                travel_m=float(actual), overlap_m=float(max(0., width)),
                fraction=float(max(0., width)/(2*half)), signed_margin_m=float(width))
        p = {key: point+offsets[1+names.index(probes[key]["stage"])] for key, point in points.items()}
        d = {key: op @ q for key, op in operators.items()}
        row = dict(time_s=float(t[j]), travel_m=travel[j].tolist(), velocity_m_s=speed[j].tolist(),
                   pose_m_rad=q.reshape(n, 6).tolist(), velocity_m_rad_s=dq.reshape(n, 6).tolist(),
                   pads=reactions, points_m={key: val.tolist() for key, val in p.items()},
                   displacement_m={key: val.tolist() for key, val in d.items()},
                   mechanical_J=float(.5*(dq @ M @ dq + q @ beam @ q)+energy),
                   loss_J=float(np.sum(state[2*size:heat_end])), effective_work_J=float(state[-2]),
                   guide_work_J=float(state[-1]))
        if beam_reads:
            # evaluate returns the physical net force before the
            # prescribed frame acceleration is subtracted.
            accel = inverse @ net - np.tile(np.r_[gravity, np.zeros(3)], n)
            row["beams"] = {name: {key: value for key,value in read(q, accel, True).items()
                                    if key not in ("root_m", "tip_m")}
                            for name,read in beam_reads.items()}
        if tangent is not None:
            if labels:
                held = np.array([item["sticking"] for item in info.values()])
                if held.any():
                    error = slip_delta(travel[j], speed[j], state)
                    if np.any(abs(error[held]) > 1e-12):
                        raise ValueError("variation velocity must respect held brakes")
            da = section_acceleration(j, sep, contacts, info) if beam_cuts else None
            variation = describe(tangent.delta, da)
            if zones:
                variation["zone_K"] = {k:float(tangent.delta[zone_start+i]/z[0])
                                       for i,(k,z) in enumerate(zones.items())}
            if brake_count:
                variation["brake_loss_J"] = dict(zip(labels[:brake_count],
                                                      tangent.delta[-2-brake_count:-2].tolist()))
            if sampled:
                variation.update(servo_order=list(servos), held_N=tangent.held.tolist(),
                                 commands_N=tangent.queue.tolist(), tick=tick,
                                 phase_s=float(t[j]-(epoch+(tick-1)*period)))
            row["variation"] = variation
        if "perturbation" in motion:
            row["perturbation"] = perturbation(j, offsets, info)
        if "spectrum" in motion:
            from ._stage_spectrum import solve
            B, D, *_ = patch(travel[j], speed[j], state)
            elastic = k*area[:,None]
            damping = c*area[:,None]
            elastic[unilateral & (sep>=0),2] = 0.
            damping[unilateral & ((sep>=0) | (rate[:,2]>=0)),2] = 0.
            K = beam + np.einsum("aji,aj,ajk->ik", B, elastic, B)
            C = np.einsum("aji,aj,ajk->ik", B, damping, B)
            for key, (i, sign, jac, clearance, spring, damper) in walls.items():
                if contacts[key]["signed_gap_m"] < 0:
                    K += spring*np.outer(jac,jac)
                    if sign*speed[j,i]+jac @ dq > 0:
                        C += damper*np.outer(jac,jac)
            for track, data in port_data.items():
                K += track.tangent(data)
            held = [h for h,key in enumerate(labels) if info[key]["sticking"]]
            rows = constraints(travel[j],speed[j],B,D)[0][held] if held else None
            row["spectrum"] = solve(motion["spectrum"], M,K,C,rows,operators,centres+offsets[1:],beam_cuts)
            row["spectrum"]["held"] = [labels[h] for h in held]
        if brake_groups:
            row["pad_brakes"] = {}
            for name, (i, members, command) in brake_groups.items():
                centre = centres[i] + offsets[i+1]
                if members[0] in bank_locks and members[0] not in planar:
                    drag = np.array([directions[locks[a][0]]*friction[a][1] for a in members])
                    for index, a in enumerate(members):
                        if a in cross_sliding:
                            drag[index] += cross_sliding[a][1]*friction[a][-1]
                else:
                    drag = np.array([np.r_[friction[a][1], 0.] for a in members])
                moment = np.cross(position[members]-centre, drag).sum(axis=0)
                row["pad_brakes"][name] = dict(
                    stage=names[i], command=float(command[j]), centre_m=centre.tolist(),
                    normal_N=float(sum(force[members, 2])), force_N=drag.sum(axis=0).tolist(),
                    moment_Nm=moment.tolist(), yaw_Nm=float(moment[2]),
                    loss_W=float(sum(friction[a][2] for a in members)),
                    loss_J=float(sum(state[heat_index[a]] for a in members)))
                if members[0] in wear:
                    row["pad_brakes"][name]["cumulative_work_J"] = [
                        float(prior_pad[a]+state[heat_index[a]]) for a in members]
        if servos:
            row["servos"] = control
            row["servo_work_J"] = sum(item["work_J"] for item in control.values())
        if brake_count:
            for device, _ in fading:
                h = device[0]
                info[labels[h]]["cumulative_work_J"] = prior[h] + sum(
                    info[labels[j]]["loss_J"] for j in device)
            for device, *_ in [*fading, *thermal_fade]:
                for h in device:
                    item = info[labels[h]]
                    item.update(static_N=float(item["_limit"]),
                                kinetic_N=float(item["_limit"]*base_kinetic[h]/base_limits[h]))
            for track in tracks.values():
                for h in track.indices:
                    item = info[labels[h]]
                    item.update(static_N=float(item["_limit"]),
                                kinetic_N=float(item["_limit"]*base_kinetic[h]/base_limits[h]))
            capacities = {a: info[labels[a]]["_limit"] for a, _ in pairs[:len(raw_pairs)]}
            info = {key: {k: v for k, v in info[key].items() if not k.startswith("_")}
                    for key in labels[:brake_count]}
            if raw_pairs:
                row["brake_pairs"] = []
                for a, b in pairs[:len(raw_pairs)]:
                    force = np.array([info[labels[h]]["force_N"] for h in (a, b)])
                    row["brake_pairs"].append(dict(
                        brakes=[labels[a], labels[b]], force_N=(force @ np.array([directions[a], directions[b]])).tolist(),
                        static_fraction=float(np.linalg.norm(force)/capacities[a]) if capacities[a] else None,
                        sticking=all(info[labels[h]]["sticking"] for h in (a, b))))
                    if a in disks:
                        row["brake_pairs"][-1].update(static_N=float(capacities[a]),
                            kinetic_N=float(capacities[a]*base_kinetic[a]/base_limits[a]))
            if single:
                row["brake"] = info["legacy"]
            else:
                row["brakes"] = info
            row["loss_J"] += sum(item["loss_J"] for item in info.values())
        if walls:
            row["walls"] = contacts
            row["loss_J"] += sum(w["loss_J"] for w in contacts.values())
        if "thermal" in motion:
            generated = row["loss_J"]
            if motors:
                row["motor_loss_J"] = float(sum(state[motor_start:motor_end]))
                generated += row["motor_loss_J"]
            stored = float(state[storage]) if powered or baths or windings or zones or tracks else generated
            row["temperature_K"] = initial + stored/capacity
            if powered or baths or windings or zones or tracks:
                if powered:
                    row["supplied_J"] = float(state[servo_start-1])
                    generated += row["supplied_J"]
                auxiliary = sum(state[motor_end:zone_start+len(zones)])
                if zones:
                    row["brake_zones"] = {
                        key: dict(temperature_K=float(temp), stored_J=float(energy),
                                  absorbed_W=float(power), to_stage_W=float(flow))
                        for key, temp, energy, power, flow in zone_rates(state, info, friction)}
                if tracks:
                    row["brake_tracks"] = {
                        key: track.rates(state[track.section], row["temperature_K"], info, True,
                                         data=port_data.get(track))
                        for key, track in tracks.items()}
                    for key, track in tracks.items():
                        if track in port_data:
                            row["brake_tracks"][key]["elastic"]["work_J"] = float(state[track.work])
                    # Plastic heat is generated inside the track port. Its
                    # mechanical exchange already enters via signed work.
                    if any(track.plastic for track in tracks.values()):
                        row["track_plastic_J"] = sum(
                            row["brake_tracks"][key]["elastic"]["plastic_J"]
                            for key, track in tracks.items() if track.plastic)
                        generated += row["track_plastic_J"]
                    if ports:
                        row["normal_work_J"] = float(sum(state[track.work] for track in port_data))
                    if any(track.elastic.tangential is not None for track in port_data):
                        row["tangential_work_J"] = 0.
                        for key, track in tracks.items():
                            if track in port_data and track.elastic.tangential is not None:
                                work = float(state[track.work+1])
                                row["brake_tracks"][key]["elastic"]["tangential_work_J"] = work
                                row["tangential_work_J"] += work
                    auxiliary += sum(r["stored_J"] for r in row["brake_tracks"].values())
                rejected = {k: float(state[storage+1+i]) for i, k in enumerate(baths)}
                row.update(bath_out_W=exchange(state), bath_out_J=rejected, stored_J=stored,
                           thermal_imbalance_J=float(generated-stored-auxiliary-sum(rejected.values())))
        if sight is not None:
            a, b = sight
            chord = p[b]-p[a]
            if not np.linalg.norm(chord):
                raise ValueError("coincident sight probes at requested travel")
            row["sight_rotation_rad"] = (np.cross(chord, d[b]-d[a])/(chord @ chord)).tolist()
        return row

    def slip_delta(x, v, y):
        # Differentiate A(q) v even when the contact centroid migrates.
        A = constraints(x, v, y=y)[0]
        change = A @ tangent.delta[size:2*size]
        if feedback and moving_rows:
            d = tangent.scale*tangent.delta
            da = constraints(x, v, y=y+d)[0] - constraints(x, v, y=y-d)[0]
            change += da @ y[size:2*size]/(2*tangent.scale)
        return change

    samples, events = [sample(0)], []
    steps = 0
    for j in range(count-1):
        interval = slice(j, j+2)
        path = CubicHermiteSpline(t[interval], travel[interval], speed[interval])

        def rhs(time, y):
            return rate_vector(time, path(time), path(time,1), path(time,2), y, region, mode)

        def crossing(a):
            def event(time, y):
                B = patch(path(time), path(time, 1), y)[0]
                return B[a, 2] @ y[:size] + gap[a]
            def gradient(time, y):
                B, D, *_ = patch(path(time), path(time, 1), y)
                speed = B[a, 2] @ y[size:2*size] + D[a, 2] @ y[:size]
                i, key = keys[a]
                normal = B[a, 2]
                if feedback and a in bounds:
                    _, sign, lo, hi, half = bounds[a]
                    centre = sign*(path(time)[i]+axial_rows[a] @ y[:size])
                    if lo-half < centre < hi+half:
                        slope = -.5*sign*(int(centre < lo+half)+int(centre > hi-half))
                        normal = normal + slope*(mid_rows[a, 2] @ y[:size])*axial_rows[a]
                return normal, speed, dict(stage=names[i], pad=key)
            event.gradient = gradient
            return event

        def wall_crossing(key, wall):
            i, sign, jac, clearance, *_ = wall
            def event(time, y):
                return clearance - sign*path(time)[i] - jac @ y[:size]
            def gradient(time, y):
                speed = -sign*path(time, 1)[i] - jac @ y[size:2*size]
                return -jac, speed, dict(stage=names[i], wall=key)
            event.gradient = gradient
            return event

        def variation_rate(time, y, servo_delta, branch, base=None, load=None):
            reference = None
            if disks and base is not None and np.any(mode == 3):
                A, _, nominal = constraints(path(time), path(time, 1), y=base)
                reference = nominal + A @ base[size:2*size]
            return rate_vector(time, path(time), path(time,1), path(time,2), y, region, mode, load=load,
                               servo_delta=servo_delta, branch=branch, reference=reference)

        left = t[j]
        cuts, ticks = intervals(path)
        for right, edges in cuts:
            region = path((left+right)/2)
            mode = None
            if labels:
                info = evaluate(left, path(left), path(left, 1), state, region)[-1]
                mode = np.array([item["_mode"] for item in info.values()])
            monitored = dict(groups)
            for h, (support, _) in normal_links.items():
                for g in disks[h]:
                    monitored[g] = support
            monitored.update(dict.fromkeys(ports, []))
            if monitored:
                # For nominal overlap the rail kinks split the interval. Monitor the last
                # loaded pad leaving, or the first pad returning to a line.
                present = geometry(region, np.zeros(n))[2] > 0
                # A zero command over this entire linear interval cannot
                # capture a stationary pad or constrain its acceleration.
                active = {h: [a for a in group if (feedback or present[a]) and
                              (h not in groups or a not in bank_locks or pad_commands[a][interval].any())]
                          for h, group in monitored.items()}

            def engagement(h, time, y):
                if h in ports:
                    track = ports[h]
                    data, _ = track.port(y[track.section], path(time), y[:size], y[size:2*size])
                    return data[-1]["elastic"]["margin_m"]
                if not active[h]:
                    return -1.
                B = patch(path(time), path(time, 1), y)[0]
                return max(min(-B[a, 2] @ y[:size] - gap[a],
                               margin(a, path(time), y[:size]) if feedback and a in bounds else np.inf)
                           for a in active[h])

            def sync_contact(time):
                # Resolve all simultaneous gap crossings on the outgoing
                # side, including rail entries. Probe only to root accuracy.
                dt = min((right-time)/2, 8*np.finfo(float).eps*(1+abs(time)))
                trial = state.copy()
                accel = rhs(time, state)[size:2*size]
                trial[:size] += (state[size:2*size] + .5*dt*accel)*dt
                for g in monitored:
                    if engagement(g, time+dt, trial) <= 0:
                        mode[g] = 2.
                    elif mode[g] == 2:
                        A, _, nominal = constraints(path(time), path(time, 1), y=state)
                        velocity = nominal + A @ state[size:2*size]
                        if g in disks:
                            mode[g] = 3. if np.linalg.norm(velocity[disks[g]]) > capture_speed else 0.
                        else:
                            mode[g] = np.sign(velocity[g]) if abs(velocity[g]) > 1e-12 else 0.

            if monitored:
                sync_contact(left)
                if bank_locks:
                    # When a group ramps up from zero, first check whether
                    # the outgoing load already exceeds its initial rating.
                    while True:
                        trial = evaluate(left, path(left), path(left, 1), state, region, mode)[-1]
                        ratio = np.array([item["_ratio"] for item in trial.values()])
                        if ratio.max() <= 1:
                            break
                        release(ratio.argmax(), [item["force_N"] for item in trial.values()], mode)

            def switch_at(h, scalar=False):
                def switch(time, y, servo_delta=None, load=None):
                    if mode[h] == 2:
                        return np.nextafter(-engagement(h, time, y), np.inf)
                    if mode[h]:
                        A, _, nominal = constraints(path(time), path(time, 1), y=y)
                        if h in disks:
                            velocity = nominal + A @ y[size:2*size]
                            slip = np.linalg.norm(velocity[disks[h]])-capture_speed
                        else:
                            slip = mode[h]*(nominal[h] + A[h] @ y[size:2*size])
                        return min(slip, engagement(h, time, y)) if h in monitored and not scalar else slip
                    need = evaluate(time, path(time), path(time, 1), y, region, mode,
                                    servo_delta=servo_delta, load=load)[-1]
                    item = need[labels[h]]
                    if h in paired:
                        margin = np.nextafter(1., np.inf) - item["_ratio"]
                        return min(margin, engagement(h, time, y)) if h in monitored and not scalar else margin
                    margin = np.nextafter(item["_limit"], np.inf) - abs(item["hold_required_N"])
                    return min(margin, engagement(h, time, y)) if h in monitored and not scalar else margin
                switch.terminal = True
                switch.direction = -1
                return switch

            while left < right:
                roots = [crossing(a) for a in channels]
                roots.extend(wall_crossing(key, wall) for key, wall in walls.items())
                for a, i, sign, lo, hi, half in rails:
                    roots.extend([rail_crossing(a, i, sign, lo-half, 1, "lo_outer"),
                                  rail_crossing(a, i, sign, hi+half, -1, "hi_outer")])
                    if feedback and tangent is not None:
                        roots.extend([rail_crossing(a, i, sign, lo+half, 1, "lo_inner"),
                                      rail_crossing(a, i, sign, hi-half, -1, "hi_inner")])
                first_switch = len(roots)
                switches = np.flatnonzero(~second_axis) if labels else []
                roots.extend(switch_at(h) for h in switches)
                result = solve_ivp(rhs, (left, right), state, method="DOP853", max_step=step,
                                   rtol=1e-8, atol=1e-13, events=roots, dense_output=tangent is not None)
                if not result.success:
                    raise ValueError(f"motion integration failed at {result.t[-1]} s: {result.message}")
                if tangent is not None:
                    gaps = roots[:first_switch if feedback else first_edge]
                    # Engagement terminates the nominal step at the same
                    # root as a normal gap or outer rail edge. Apply one
                    # jump using both changes, even if solve_ivp omitted
                    # the nonterminal copy of the event.
                    linked = None
                    if result.status:
                        time, y = result.t[-1], result.y[:, -1]
                        h = next(switches[i] for i, ts in enumerate(result.t_events[first_switch:]) if len(ts))
                        near = [i for i, g in enumerate(gaps) if abs(g(time, y)) <= 1e-14]
                        if right-time <= 32*np.spacing(abs(right)) or len(near) > 1:
                            raise ValueError("variation unresolved at simultaneous switch or cut")
                        if near:
                            index = near[0]
                            pad = (channels[index] if index < len(channels) else
                                   rails[(index-first_edge)//4][0] if index >= first_edge else None)
                            if (h not in monitored or pad not in active.get(h, []) or abs(engagement(h, time, y)) > 1e-14
                                    or index >= first_edge and (index-first_edge)%4 >= 2):
                                raise ValueError("variation unresolved at simultaneous switch or cut")
                            linked = index
                    branch = tangent.advance(result, gaps, variation_rate, step, linked)
                steps += len(result.t)-1
                for a, times, states in zip(channels, result.t_events, result.y_events):
                    i, key = keys[a]
                    for time, y in zip(times, states):
                        *_, relative, area, mid, _, _, _, _ = evaluate(time, path(time), path(time, 1), y, region)
                        rate = relative[a, 2]
                        if area[a] and rate and time > left:
                            events.append(dict(time_s=float(time), stage=names[i], pad=key,
                                               event="impact" if rate < 0 else "lift_off",
                                               gap_rate_m_s=float(rate)))
                for h, (key, (i, sign, jac, *_)) in enumerate(walls.items(), len(channels)):
                    for time, y in zip(result.t_events[h], result.y_events[h]):
                        rate = -sign*path(time, 1)[i] - jac @ y[size:2*size]
                        if rate and time > left:
                            events.append(dict(time_s=float(time), stage=names[i], wall=key,
                                               event="wall_impact" if rate < 0 else "wall_exit",
                                               gap_rate_m_s=float(rate)))
                for r, (a, i, sign, *_) in enumerate(rails):
                    for side, inward in enumerate((1, -1)):
                        index = first_edge + (4 if feedback and tangent is not None else 2)*r + side
                        for time, y in zip(result.t_events[index], result.y_events[index]):
                            rate = inward*sign*(path(time, 1)[i] + axial_rows[a] @ y[size:2*size])
                            if time > left and rate:
                                rail_events.append(dict(time_s=float(time), stage=names[i], pad=keys[a][1],
                                    event="entry" if rate > 0 else "exit", inward_speed_m_s=float(rate)))
                state = result.y[:, -1]
                if not result.status:
                    break
                time = result.t[-1]
                h = next(switches[i] for i, ts in enumerate(result.t_events[first_switch:]) if len(ts))
                before = mode.copy()
                if tangent is not None:
                    incoming = variation_rate(time, state, None, branch)
                    if linked is not None:
                        normal, speed_at_root, detail = gaps[linked].gradient(time, state)
                        if not speed_at_root or (speed_at_root > 0) != branch[linked]:
                            raise ValueError("variation unresolved at grazing engagement")
                        shift = float(-normal @ tangent.delta[:size]/speed_at_root)
                    else:
                        if mode[h] == 2:
                            raise ValueError("variation unresolved at untracked seating")
                        if mode[h] == 3:
                            # Differentiate the squared capture radius
                            # directly. Dense interpolation at the tiny
                            # disk rim can bias a temporal stencil.
                            x, v = path(time), path(time, 1)
                            A, D, nominal = constraints(x, v, y=state)
                            local = (nominal + A @ state[size:2*size])[disks[h]]
                            acceleration = (projection*path(time, 2)[indices] +
                                            D @ state[size:2*size] + A @ incoming[size:2*size])
                            slope = local @ acceleration[disks[h]]
                            if slope >= 0:
                                raise ValueError("variation unresolved at grazing disk capture")
                            shift = float(-(local @ slip_delta(x, v, state)[disks[h]])/slope)
                        else:
                            shift = tangent.brake_shift(result, switch_at(h, scalar=True))
                info = evaluate(time, path(time), path(time, 1), state, region, mode)[-1]
                if monitored:
                    sync_contact(time)
                if before[h] == 2 or mode[h] == 2:
                    pass  # seating or opening already handled
                elif mode[h]:
                    # Remove root-finder roundoff without disturbing other locks.
                    # A terminal event may hide simultaneous roots. Capture
                    # every moving line at rest with the same slip tolerance
                    # as initialization, then recheck all holding capacities.
                    A, _, nominal = constraints(path(time), path(time, 1), y=state)
                    slip = nominal + A @ state[size:2*size]
                    mode[(abs(mode) == 1) & (abs(slip) <= 1e-12)] = 0.
                    if planar:
                        for a, b in pairs:
                            if mode[a] == 3 and np.linalg.norm(slip[[a, b]]) <= capture_speed:
                                mode[[a, b]] = 0.
                    mode[disks.get(h, h)] = 0.
                    locked = mode == 0
                    mobility = A @ inverse @ A.T
                    error = slip[locked]
                    block = mobility[np.ix_(locked, locked)]
                    correction = (np.linalg.lstsq(block, error, rcond=None)[0] if planar
                                  else np.linalg.solve(block, error))
                    state[size:2*size] -= inverse @ A[locked].T @ correction
                else:
                    load = [item["force_N"] for item in info.values()]
                    release(h, load, mode)
                # A switch can immediately overload other locks.
                while True:
                    info = evaluate(time, path(time), path(time, 1), state, region, mode)[-1]
                    demand = np.array([item["hold_required_N"] for item in info.values()])
                    ratio = np.array([item["_ratio"] for item in info.values()])
                    if ratio.max() <= 1:
                        break
                    release(ratio.argmax(), demand, mode)
                if tangent is not None:
                    changed = set(np.flatnonzero(before != mode))
                    device = next((set(pair) for pair in pairs if h in pair), {h})
                    if (not changed or not changed <= device or
                            (h not in disks and len(changed) != 1)):
                        raise ValueError("variation unresolved at simultaneous switches or opening")
                    if linked is not None:
                        if 2. not in (before[h], mode[h]) or not mode[h]:
                            raise ValueError("variation unresolved at simultaneous lock and engagement")
                        branch[linked] = not branch[linked]
                        event = "opening" if mode[h] == 2 else "seating"
                    else:
                        if mode[h] == 2:
                            raise ValueError("variation unresolved at untracked opening")
                        if h not in disks and len(device) == 2 and not any(before[list(device)]):
                            loads = [abs(load[k]) for k in device]
                            if np.isclose(*loads, rtol=1e-10, atol=0.):
                                raise ValueError("variation unresolved at paired release tie")
                        h = min(changed) if h not in disks else disks[h][0]
                        event = "breakaway" if not before[h] else "reverse" if mode[h] else "stick"
                    tangent.delta += (incoming-variation_rate(time, state, None, branch))*shift
                    if event == "stick":
                        # Correct the moving constraint in the mass metric.
                        error = slip_delta(path(time), path(time, 1), state)[locked]
                        correction = (np.linalg.lstsq(block, error, rcond=None)[0] if planar
                                      else np.linalg.solve(block, error))
                        tangent.delta[size:2*size] -= inverse @ A[locked].T @ correction
                    identity = (dict(pads=[keys[a][1] for a in groups[h]]) if h in groups
                                else dict(brakes=[labels[k] for k in disks[h]]) if h in disks
                                else dict(brake=labels[h]))
                    if linked is not None:
                        identity.update({k:v for k,v in detail.items() if k != "stage"})
                    tangent.crossings.append(dict(time_s=float(time), shift_s=shift, event=event,
                                                  stage=names[indices[h]], **identity))
                if groups and feedback:
                    present = patch(path(time), path(time, 1), state)[2] > 0
                for i in np.flatnonzero(before != mode):
                    if second_axis[i] or (i in disks and 2. in (before[i], mode[i])):
                        continue
                    if i in ports and 2. in (before[i], mode[i]):
                        continue
                    event = "breakaway" if not before[i] else "reverse" if mode[i] else "stick"
                    entry = dict(time_s=float(time), stage=names[indices[i]], event=event)
                    if i in groups:
                        if 2. in (before[i], mode[i]):
                            continue  # already covered by contact events
                        for a in groups[i]:
                            if (info[labels[i]]["_limit"] and crossing(a)(time, state) < 0 and present[a]
                                    and (a not in bank_locks or pad_level(a, time, state) > 0)):
                                events.append(dict(entry, pad=keys[a][1]))
                    else:
                        if not single:
                            entry["brake"] = labels[i]
                        events.append(entry)
                if time <= left and np.array_equal(before, mode):
                    raise ValueError("unresolved brake transition, refine the motion step")
                left = time
            if edges:
                separation = evaluate(right, path(right), path(right, 1), state)[5]
                for a, speed_in in edges:
                    i, key = keys[a]
                    kind = "edge_exit" if speed_in < 0 else "edge_entry"
                    if speed_in > 0 and unilateral[a] and separation[a] < 0:
                        kind = "edge_impact"
                    events.append(dict(time_s=float(right), stage=names[i], pad=key,
                                       event=kind, inward_speed_m_s=float(speed_in),
                                       signed_gap_m=float(separation[a]) if unilateral[a] else None))
            if right in ticks:
                # Force jumps can release a stationary constraint without
                # a continuous root in either adjacent ODE segment.
                args = path(right), path(right, 1), state
                before = evaluate(right, *args)[-1] if labels else {}
                if ticks[right] == "sample":
                    latch()
                else:
                    held_force[:] = commands[0]
                    if tangent is not None:
                        tangent.held[:] = tangent.queue[0]
                if labels:
                    after = evaluate(right, *args)[-1]
                    for h, key in enumerate(labels):
                        if second_axis[h]:
                            continue
                        if before[key]["sticking"] and not after[key]["sticking"]:
                            entry = dict(time_s=float(right), stage=names[indices[h]], event="breakaway")
                            if h in groups:
                                for a in groups[h]:
                                    if (crossing(a)(right, state) < 0 and patch(*args)[2][a] > 0
                                            and (a not in bank_locks or np.interp(right, t, pad_commands[a]) > 0)):
                                        events.append(dict(entry, pad=keys[a][1]))
                            else:
                                if not single:
                                    entry["brake"] = key
                                events.append(entry)
            left = right
        samples.append(sample(j+1))
    def balance(r):
        return r["mechanical_J"] + r["loss_J"] - r["effective_work_J"] - r["guide_work_J"] - r.get("servo_work_J", 0.) - r.get("normal_work_J", 0.) - r.get("tangential_work_J", 0.)

    restart = dict(boundary=boundary(-1), state=state.tolist())
    if sampled:
        restart["controller"] = dict(epoch_s=epoch, tick=tick, commands_N=commands.tolist())
        if lag:
            restart["controller"]["held_N"] = held_force.tolist()
    audit = dict(rail_events=sorted(rail_events, key=lambda r: r["time_s"])) if rails else {}
    if tangent is not None:
        restart["variation"] = tangent.restart()
        audit["variation"] = dict(steps=tangent.steps, crossings=tangent.crossings,
                                  difference_scale=tangent.scale)
    return dict(frame=frame, order=names, motion=dict(samples=samples, steps=steps, **audit,
                events=sorted(events, key=lambda r: r["time_s"]),
                imbalance_J=balance(samples[-1])-balance(samples[0]),
                restart=restart))
