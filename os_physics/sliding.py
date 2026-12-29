"""Axial sliding on two deforming lines, with history attached to side A."""
import numpy as np

_X, _W = np.polynomial.legendre.leggauss(8)


def _stroke(x, left, right, spring, stiffness, limit):
    """One segment in normalized time. Return extension, slip and work ledgers."""
    length = right-left
    gap = x-left
    ratio = (length[1]-length[0])/length[0]
    velocity = (gap[1]-gap[0]) - ratio*gap[0]
    # Relative velocity excludes advection of the contact interpolation point.
    # It is velocity/(1+ratio*t), hence has constant sign on this segment.
    def travel(t):
        return velocity*(np.log1p(ratio*t)/ratio if ratio else t)

    distance = travel(1.)
    radius = limit/stiffness
    end = np.clip(spring+distance, -radius, radius)
    plastic = distance - (end-spring)
    split = 1.
    if abs(spring+distance) > radius:
        target = (end-spring)/velocity
        split = np.clip(np.expm1(ratio*target)/ratio if ratio else target, 0., 1.)
    else:
        plastic = 0.
    # Integrate work of the actuators independently of the energy increment.
    work = np.zeros(3)
    share = np.zeros(2)
    residence = np.zeros(2)
    for start, stop in ((0., split), (split, 1.)):
        if stop == start:
            continue
        time = start + (stop-start)*(_X+1)/2
        weights = _W*(stop-start)/2
        f = (gap[0]+time*(gap[1]-gap[0]))/(length[0]*(1+ratio*time))
        force = stiffness*np.clip(spring+travel(time), -radius, radius)
        shapes = np.array([1-f, f])
        residence += shapes @ weights
        work[0] += (x[1]-x[0])*(weights @ force)
        work[1:] -= (np.array([left[1], right[1]])-np.array([left[0], right[0]])) * (
            shapes @ (weights*force))
        if start == split:
            share = shapes @ (weights/(1+ratio*time))
            share /= share.sum()
    return end, abs(plastic), work, share, residence


def _driven(command, track, extension, k, caps, drive, conductance):
    """Equilibrate one spring-driven point with a linearly varying Coulomb cap."""
    from scipy.optimize import brentq

    speed = command[1]-command[0]
    rates = track[1]-track[0]
    dc = caps[1]-caps[0]
    elastic = 1/(1+k/drive)
    force = np.clip(k*extension, -caps[0], caps[0])
    t = 0.
    path = []
    work_b = np.zeros_like(rates)
    heat = np.zeros_like(rates)
    residence = np.zeros_like(rates)
    work_a = slip = 0.
    start = command[0]-force/drive
    if start < track[0, 0] or start > track[0, -1]:
        raise ValueError("B must cover driven A")
    j = int(np.clip(np.searchsorted(track[0], start)-1, 0, len(rates)-2))
    transitions = 0
    while t < 1:
        transitions += 1
        if transitions > 12*len(rates):
            raise ValueError("unresolved sliding events, subdivide the stroke")
        if j < 0 or j >= len(rates)-1:
            raise ValueError("B must cover driven A")
        pair = slice(j, j+2)
        left, right = track[0, pair]+t*rates[pair]
        length = right-left
        f = np.clip((start-left)/length, 0., 1.)
        slope = rates[j+1]-rates[j]
        q = slope/length
        v = speed-rates[j]-slope*f
        cap = (1-t)*caps[0]+t*caps[1]
        # At a cap, stick only when the elastic trial stays inside. At a
        # tangency, increasing outward rate also initiates sliding.
        side = np.sign(force) if force else np.sign(v)
        outward = side*k*elastic*v
        tol = 1e-13*max(abs(outward), abs(dc))
        sliding = abs(force) >= cap and (
            outward > dc+tol or (abs(outward-dc) <= tol and -q*outward > 0))
        p = 1. if sliding else elastic
        # Sliding holds F at side*cap, so x' = command' - side*dc/drive.
        if sliding:
            v -= side*dc/drive
        if (f == 1 and v > 0) or (f == 0 and v < 0):
            j += 1 if v > 0 else -1
            continue
        if not path or path[-1] != j:
            path.append(j)

        def relative(u):
            if not q:
                return v*u
            log = np.log1p(q*u)
            return v/q*(log if p == 1 else np.expm1((1-p)*log)/(1-p))

        def fraction(u):
            if not q:
                return f+p*v*u/length
            return f-v/slope*np.expm1(-p*np.log1p(q*u))

        def traction(u):
            return force+side*dc*u if sliding else force+k*p*relative(u)

        duration = 1-t
        event = "end"
        edge = 1 if v > 0 else 0
        if (fraction(duration)-edge)*v > 0:
            duration = brentq(lambda u: fraction(u)-edge, 0., duration, xtol=1e-20)
            event = "cross"
        if sliding:
            # Signed plastic rate may vanish as the current segment stretches.
            if side*k*v/(1+q*duration) < dc-tol and q and dc:
                duration = np.clip((side*k*v/dc-1)/q, 0., duration)
                event = "stick"
        else:
            for sign in (-1, 1):
                # The signed elastic trial minus the cap has at most one
                # interior maximum. Search its rising part for first yield.
                rate = sign*k*p*v
                end_rate = rate/(1+q*duration)**p
                low, peak = 0., duration
                if rate > dc > end_rate:
                    peak = np.expm1(np.log(rate/dc)/p)/q
                elif rate < dc < end_rate:
                    low = np.expm1(np.log(rate/dc)/p)/q

                def excess(u):
                    return sign*traction(u)-(cap+dc*u)

                if excess(peak) > 1e-14*max(cap, abs(dc), abs(rate)):
                    duration = brentq(excess, low, peak, xtol=1e-20)
                    event = "yield"
                    side = sign
        u = (_X+1)*duration/2
        w = _W*duration/2
        shape = np.array([1-fraction(u), fraction(u)])
        # Integrate G(t) against moving shape functions on each event span.
        g = conductance[0]+(conductance[1]-conductance[0])*(t+u)
        residence[pair] += shape @ (w*g)
        weighted = w*traction(u)
        work_a += speed*weighted.sum()
        work_b[pair] -= rates[pair]*(shape @ weighted)
        if sliding:
            ds = abs(relative(duration)-side*dc*duration/k)
            slip += ds
            if dc:
                plastic_rate = v/(1+q*u)-side*dc/k
                heat[pair] += shape @ (w*np.abs(traction(u)*plastic_rate))
            elif duration:
                weights = w/(1+q*u)
                heat[pair] += cap*ds*(shape @ weights)/weights.sum()
        force = traction(duration)
        f_end = np.clip(fraction(duration), 0., 1.)
        t += duration
        bound = (1-t)*caps[0]+t*caps[1]
        force = side*bound if sliding or event == "yield" else np.clip(force, -bound, bound)
        if event == "end" or t >= 1:
            break
        if event == "cross":
            node = j+edge
            start = track[0, node]+t*rates[node]
            j += 2*edge-1
        else:
            start = command[0]+t*speed-force/drive
    reaction = np.zeros_like(rates)
    reaction[pair] = force*np.array([1-f_end, f_end])
    return force/k, slip, work_a, work_b, heat, path, reaction, residence


def _coupled(command, track, extension, k, drive, closure, kn, beta, mu, intercept, slope):
    """Reciprocal pad elasticity on a rigid translating track, one closed interval."""
    motion = track[1]-track[0]
    if not np.allclose(motion, motion[0], rtol=0, atol=32*np.finfo(float).eps*np.max(abs(track))):
        raise ValueError("shear_per_closure requires rigid translation of B")
    grid = track[0]
    dx = command[1]-command[0]
    dc = closure[1]-closure[0]
    compliance = 1/k+1/drive
    travel = dx-motion[0]-beta*dc
    initial = k*extension
    trial = initial+travel/compliance
    # N = kn*c - beta*F, so the Coulomb interval is asymmetric.
    sign = 1 if trial >= 0 else -1
    bound = sign*mu*kn*closure/(1+sign*mu*beta)
    split = 1.
    end = trial
    if sign*(trial-bound[1]) > 0:
        start_margin = max(0., sign*(bound[0]-initial))
        split = start_margin/(start_margin+sign*(trial-bound[1]))
        end = bound[1]
    at_split = initial+split*travel/compliance
    slip = abs(travel-compliance*(end-initial)) if split < 1 else 0.
    path = []
    residence = np.zeros_like(grid)
    heat = np.zeros_like(grid)
    weighted_force = np.zeros_like(grid)
    for lo, hi, f0, f1 in ((0., split, initial, at_split), (split, 1., at_split, end)):
        if hi <= lo:
            continue
        # Actual pad position in B coordinates. Each branch is affine.
        x = command[0]+np.array([lo, hi])*(dx-motion[0])-np.array([f0, f1])/drive
        if min(x) < grid[0] or max(x) > grid[-1]:
            raise ValueError("B must cover coupled A")
        nodes = grid[(grid > min(x)) & (grid < max(x))]
        cuts = np.r_[0., np.sort((nodes-x[0])/(x[1]-x[0])), 1.]
        for a, b in zip(cuts[:-1], cuts[1:]):
            u = np.array([a, b])
            pos = x[0]+u*(x[1]-x[0])
            j = int(np.clip(np.searchsorted(grid, pos.mean())-1, 0, len(grid)-2))
            if not path or path[-1] != j:
                path.append(j)
            pair = slice(j, j+2)
            f = (pos-grid[j])/(grid[j+1]-grid[j])
            shape = np.array([1-f, f])
            force = f0+u*(f1-f0)
            # Exact integral of two linear factors from their endpoint values.
            weighted = shape @ (force+force.sum())*((b-a)/6)
            weighted_force[pair] += (hi-lo)*weighted
            compression = closure[0]+dc*(lo+(hi-lo)*u)
            g = intercept+slope*(kn*compression-beta*force)
            residence[pair] += (hi-lo)*(b-a)/6*(shape @ (g+g.sum()))
            if lo == split:
                heat[pair] += slip*abs(weighted)
    reaction = np.zeros_like(grid)
    reaction[pair] = end*shape[:, -1]
    mean_force = .5*(split*(initial+at_split)+(1-split)*(at_split+end))
    return (end/k, slip, dx*mean_force, -motion*weighted_force, heat, path, reaction, residence,
            -beta*dc*mean_force, kn*closure[1]-beta*end)


def _bath_steps(network, count, indices):
    """Select or repeat interval baths without changing constant rows."""
    def select(value):
        if np.isscalar(value):
            return value
        if len(value) != count:
            raise ValueError("bath history needs one value per sliding interval")
        if np.isscalar(indices):
            item = value[indices]
            if not np.isscalar(item):
                raise ValueError("bath history needs scalar values")
            return item
        return np.asarray(value, float)[indices].tolist()

    result = network.copy()
    if "coolant_streams" in network:
        result["coolant_streams"] = []
        for row in network["coolant_streams"]:
            if "feeds" in row:
                feeds = [dict(feed,inlet_K=select(feed["inlet_K"]),
                              mass_rate_kg_s=select(feed["mass_rate_kg_s"])) for feed in row["feeds"]]
                result["coolant_streams"].append(dict(row,feeds=feeds))
                continue
            key = "mass_rate_kg_s" if "fluid" in row else "capacity_rate_W_K"
            result["coolant_streams"].append(dict(row, inlet_K=select(row["inlet_K"]),
                                                  **{key: select(row[key])}))
    if "convection" in network:
        result["convection"] = [[i, select(ha), select(air)] for i,ha,air in network["convection"]]
    if "radiation" in network:
        result["radiation"] = [[*prefix, select(sky)] for *prefix,sky in network["radiation"]]
    return result


def _moving_balance(network, times, loads, history):
    """Hold residence-averaged edges for one interval, then rebuild the operator."""
    from .thermal import solve as balance

    if "initial_K" not in network:
        raise ValueError("moving contact needs initial_K")
    temperatures = [network["initial_K"]]
    iterations, intervals = [], []
    peak = factors = 0
    for dt, load, row in zip(np.diff(times), loads, history):
        links = [*network.get("links", []), *row["contact_links"]]
        step = _bath_steps(network, len(loads), len(intervals))
        step.update(initial_K=temperatures[-1], links=links)
        result = balance(**step, times_s=[0., float(dt)], extra_power_W=[load])
        temperatures.append(result["temperature_K"])
        iterations.extend(result["iterations"])
        intervals.extend(result["intervals"])
        peak = max(peak, result["residual_W"])
        factors += result["factorizations"]
        begin = len(network.get("links", []))
        row["contact_W"] = result["link_W"][begin:len(links)]
        if network.get("path_energy"):
            paths = result["intervals"][0]["paths"]
            row["contact_J"] = paths["link_J"][begin:len(links)]
            split = len(row["heat_a_W"])
            keys = ("input_J", "exported_J", "environment_J", "sink_J", "stored_J", "imbalance_J")
            end = split+len(row["heat_b_W"])
            groups = {"a": slice(split), "b": slice(split, end)}
            if len(load) > end:
                groups["auxiliary"] = slice(end, None)
            row["side_energy"] = {name: {key: sum(paths[key][part]) for key in keys}
                                  for name, part in groups.items()}
    result.update(history_K=temperatures, iterations=iterations, intervals=intervals,
                  times_s=(times-times[0]).tolist(), factorizations=factors, residual_W=peak)
    return result


def _energy(result, times, network, scheduled):
    """Close the external energy balance without counting friction heat twice."""
    from math import fsum

    baseline = fsum(network["power_W"])
    previous = result.get("initial_normal_stored_J", 0.)
    rows = []
    for dt, step, thermal in zip(np.diff(times), result["history"], result["thermal"]["intervals"]):
        mechanical = step.get("total_stored_J", step["stored_J"])
        work = fsum(step["work_a_J"] + step["work_b_J"] + step.get("normal_work_J", []))
        external = float(dt)*(baseline+fsum(scheduled[len(rows)]))
        deposited = thermal["input_J"]-external
        change = mechanical-previous
        imbalance = fsum((work, external, -change, -thermal["stored_J"],
                          -thermal["environment_J"], -thermal["sink_J"]))
        rows.append(dict(work_J=work, external_heat_J=external,
                         mechanical_change_J=change, thermal_change_J=thermal["stored_J"],
                         environment_J=thermal["environment_J"], sink_J=thermal["sink_J"],
                         dissipation_J=step["dissipated_J"], deposited_J=deposited,
                         conversion_error_J=step["dissipated_J"]-deposited,
                         imbalance_J=imbalance))
        previous = mechanical
    peak = max(range(len(rows)), key=lambda i: abs(rows[i]["imbalance_J"]))
    return dict(intervals=rows, total={key: fsum(row[key] for row in rows) for key in rows[0]},
                peak_interval=peak, peak_abs_imbalance_J=abs(rows[peak]["imbalance_J"]),
                includes_normal_work="initial_normal_stored_J" in result)


def _feedback(base, prescribed, coefficients, tolerance, limit, replay):
    """Iterate sampled closure without replacing the one-way solution."""
    initial = np.asarray(base["thermal"]["history_K"][0])
    gain = np.asarray(coefficients, float)
    if gain.shape != (prescribed.shape[1], len(initial)) or not np.isfinite(gain).all():
        raise ValueError("thermal_closure_m_K needs finite rows per A point and columns per thermal node")
    if type(limit) is not int or limit < 1:
        raise ValueError("feedback_iterations must be a positive integer")
    if tolerance is None:
        if limit != 1:
            raise ValueError("provide feedback_tolerance_m for multiple iterations")
    elif not np.isscalar(tolerance) or not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("positive feedback_tolerance_m required")

    def shift(result):
        return (np.asarray(result["thermal"]["history_K"])-initial) @ gain.T

    correction = shift(base)
    errors = []
    status = "single_replay" if tolerance is None else "iteration_limit"
    for _ in range(limit):
        applied = prescribed+correction
        candidate = replay(applied)
        following = shift(candidate)
        residual = following-correction
        errors.append(float(np.max(abs(residual))))
        if tolerance is not None and errors[-1] <= tolerance:
            status = "converged"
            break
        correction = following

    def difference(name):
        return (np.array([x[name] for x in candidate["history"]])
                - np.array([x[name] for x in base["history"]])).tolist()

    return dict(status=status, max_abs_residual_m=errors, residual_m=residual.tolist(),
                closure_m=applied.tolist(),
                changed_at_samples=((applied > 0) != (prescribed > 0)).tolist(),
                delta_contact_fraction=difference("contact_fraction"),
                delta_normal_N=difference("normal_N"), delta_dissipated_J=difference("dissipated_J"),
                delta_temperature_K=(np.array(candidate["thermal"]["history_K"])
                                     - base["thermal"]["history_K"]).tolist(),
                replay=candidate)


def _events(t, closure):
    """Time-ordered transitions into/out of strictly positive compression."""
    events = []
    for step, point in np.argwhere(np.diff(closure > 0, axis=0)):
        start, end = closure[step:step+2, point]
        time = t[step]+(t[step+1]-t[step])*start/(start-end)
        events.append(dict(time_s=float(time), point=int(point), interval=int(step),
                           transition="engage" if end > 0 else "release"))
    return sorted(events, key=lambda row: row["time_s"])


def solve(frame, source, times_s, a_m, b_m, stiffness_N_m, normal_N=None, friction=None, heat_to_a=None, network=None,
          drive_N_m=None, contact_W_K=None, closure_m=None, normal_stiffness_N_m=None,
          shear_per_closure=None, thermal_closure_m_K=None, feedback_tolerance_m=None,
          feedback_iterations=1, passive_tolerance_K=None, contact_W_KN=None):
    """Map axial positions or compliant drive commands to nodal reactions and interval heat."""
    return _solve(**locals())


def _solve(frame, source, times_s, a_m, b_m, stiffness_N_m, normal_N=None, friction=None,
           heat_to_a=None, network=None, drive_N_m=None, contact_W_K=None, closure_m=None,
           normal_stiffness_N_m=None, shear_per_closure=None, thermal_closure_m_K=None,
           feedback_tolerance_m=None, feedback_iterations=1, passive_tolerance_K=None,
           reversible_heat=None, contact_W_KN=None):
    if passive_tolerance_K is not None and (thermal_closure_m_K is None
            or shear_per_closure is not None or feedback_tolerance_m is not None):
        raise ValueError("passive_tolerance_K requires thermal_closure_m_K without "
                         "shear_per_closure or feedback_tolerance_m")
    if not all(isinstance(v, str) and v.strip() for v in (frame, source)):
        raise ValueError("provide frame with axis and source")
    if thermal_closure_m_K is not None:
        if network is None or closure_m is None:
            raise ValueError("thermal_closure_m_K requires network and closure_m")
    elif feedback_tolerance_m is not None or feedback_iterations != 1:
        raise ValueError("feedback controls require thermal_closure_m_K")
    t = np.asarray(times_s, float)
    if t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all() or min(np.diff(t)) <= 0:
        raise ValueError("provide increasing times_s")
    a, b = np.asarray(a_m, float), np.asarray(b_m, float)
    for positions, size in ((a, 1), (b, 2)):
        if (positions.ndim != 2 or len(positions) != len(t) or positions.shape[1] < size
                or not np.isfinite(positions).all() or np.any(np.diff(positions, axis=1) <= 0)):
            raise ValueError("provide ordered material coordinates at each time, at least two on B")
    if drive_N_m is None and (np.any(a[:, 0] < b[:, 0]) or np.any(a[:, -1] > b[:, -1])):
        raise ValueError("B must cover A throughout motion")
    k, normal = np.asarray(stiffness_N_m, float), np.asarray(normal_N, float)
    if k.shape != a[0].shape or not np.isfinite(k).all() or min(k) <= 0:
        raise ValueError("positive stiffness per A point required")
    if closure_m is not None or normal_stiffness_N_m is not None:
        if normal_N is not None:
            raise ValueError("choose normal_N or closure_m with normal_stiffness_N_m")
        closure = np.asarray(closure_m, float)
        kn = np.asarray(normal_stiffness_N_m, float)
        if closure.shape != a.shape or not np.isfinite(closure).all():
            raise ValueError("finite closure_m per time and A point required")
        if kn.shape != k.shape or not np.isfinite(kn).all() or min(kn) <= 0:
            raise ValueError("positive normal_stiffness_N_m per A point required")
        normal = kn*np.maximum(closure, 0.)
    varying = normal.ndim == 2
    if normal.shape == k.shape:
        normal = np.broadcast_to(normal, a.shape)
    if normal.shape != a.shape or not np.isfinite(normal).all() or np.any(normal < 0):
        raise ValueError("nonnegative normal_N per A point or per time and point required")
    if (friction is None or heat_to_a is None or not np.isfinite([friction, heat_to_a]).all() or friction < 0
            or not 0 <= heat_to_a <= 1):
        raise ValueError("nonnegative friction and heat_to_a in [0,1] required")
    if shear_per_closure is not None:
        beta = np.asarray(shear_per_closure, float)
        if (closure_m is None or beta.shape != k.shape or not np.isfinite(beta).all()
                or np.any(abs(beta)*friction >= 1)):
            raise ValueError("shear_per_closure requires closure_m and |beta|*friction < 1 per A")
    if drive_N_m is not None:
        drive = np.asarray(drive_N_m, float)
        if drive.shape != k.shape or not np.isfinite(drive).all() or min(drive) <= 0:
            raise ValueError("positive drive_N_m required per A point")
    conductance = slope = np.zeros_like(k)
    if contact_W_KN is not None:
        slope = np.asarray(contact_W_KN, float)
        if (contact_W_K is None or slope.shape != k.shape
                or not np.isfinite(slope).all() or min(slope) < 0):
            raise ValueError("contact_W_KN needs contact_W_K and nonnegative slope per A point")
    if contact_W_K is not None:
        conductance = np.asarray(contact_W_K, float)
        if (network is None or conductance.shape != k.shape
                or not np.isfinite(conductance).all() or min(conductance) < 0):
            raise ValueError("contact_W_K needs network and nonnegative conductance per A point")
    caps = friction*normal
    springs = np.zeros_like(k)
    history = []
    for step, dt in enumerate(np.diff(t)):
        old = .5*k @ (springs**2)
        if drive_N_m is not None:
            old += .5*np.sum((k*springs)**2/drive)
        x, y = a[step:step+2], b[step:step+2]
        heat = np.zeros_like(y[0])
        reaction = np.zeros_like(heat)
        work_b = np.zeros_like(heat)
        work_a = np.zeros_like(k)
        slip = np.zeros_like(k)
        loss = np.zeros_like(k)
        limit = caps[step]
        paths = []
        links = {}
        fraction = np.zeros_like(k)
        normal_correction = np.zeros_like(k)
        endpoint_load = normal[step+1].copy()
        for i, pos in enumerate(x.T):
            if not normal[step:step+2, i].any():
                springs[i] = 0.
                paths.append([])
                continue
            if drive_N_m is not None or varying:
                track = y
                fraction[i] = 1.
                if closure_m is not None:
                    # Trim the open part before interpolating the cap or tracking slip.
                    c = closure[step:step+2, i]
                    if min(c) < 0:
                        fraction[i] = max(c)/(max(c)-min(c))
                        cut = c[0]/(c[0]-c[1])
                        knots = np.array([0., cut] if c[0] > 0 else [cut, 1.])
                        interp = np.column_stack((1-knots, knots))
                        pos, track = interp @ pos, interp @ y
                if shear_per_closure is not None:
                    (springs[i], slip[i], work_a[i], wb, energy, path, forces, residence,
                     normal_correction[i], endpoint_load[i]) = _coupled(
                        pos, track, springs[i], k[i], np.inf if drive_N_m is None else drive[i],
                        np.maximum(c, 0.), kn[i], beta[i], friction, conductance[i], slope[i])
                else:
                    springs[i], slip[i], work_a[i], wb, energy, path, forces, residence = _driven(
                        pos, track, springs[i], k[i], caps[step:step+2, i],
                        np.inf if drive_N_m is None else drive[i],
                        conductance[i]+slope[i]*normal[step:step+2, i])
                loss[i] = energy.sum()
                if contact_W_K is not None:
                    for j in np.flatnonzero(residence > 0):
                        links[i, int(j)] = fraction[i]*residence[j]
                reaction += forces
                work_b += wb
                heat += (1-heat_to_a)*energy
                paths.append(path)
                continue
            gap = pos[:, None]-y
            cross = (gap[0] > 0) != (gap[1] > 0)
            knots = np.unique(np.r_[0., gap[0, cross]/(gap[0, cross]-gap[1, cross]), 1.])
            path = []
            for lo, hi in zip(knots[:-1], knots[1:]):
                mid = (lo+hi)/2
                j = int(np.clip(np.sum((1-mid)*gap[0]+mid*gap[1] > 0)-1, 0, len(heat)-2))
                path.append(j)
                pair = slice(j, j+2)
                interp = np.array([[1-lo, lo], [1-hi, hi]])
                left, right = (interp @ y[:, pair]).T
                springs[i], ds, work, share, residence = _stroke(
                    interp @ pos, left, right, springs[i], k[i], limit[i])
                if contact_W_K is not None:
                    g = conductance[i]+slope[i]*normal[step, i]
                    for node, weight in enumerate(residence, j):
                        links[i, node] = links.get((i, node), 0.)+(hi-lo)*weight*g
                slip[i] += ds
                work_a[i] += work[0]
                work_b[pair] += work[1:]
                heat[pair] += (1-heat_to_a)*limit[i]*ds*share
            loss[i] = limit[i]*slip[i]
            paths.append(path)
            f = (pos[1]-left[1])/(right[1]-left[1])
            reaction[pair] += k[i]*springs[i]*np.array([1-f, f])
        stored = .5*k @ (springs**2)
        if drive_N_m is not None:
            drive_energy = .5*np.sum((k*springs)**2/drive)
            stored += drive_energy
            actual = x[1]-k*springs/drive
            if np.any(np.diff(actual) <= 0):
                raise ValueError("driven A positions must stay ordered")
        dissipated = loss.sum()
        history.append(dict(time_s=float(t[step+1]), segments=paths, extension_m=springs.tolist(),
                            slip_m=slip.tolist(), reaction_a_N=(-k*springs).tolist(),
                            reaction_b_N=reaction.tolist(), work_a_J=work_a.tolist(),
                            work_b_J=work_b.tolist(), stored_J=float(stored),
                            dissipated_J=float(dissipated), heat_a_W=(heat_to_a*loss/dt).tolist(),
                            heat_b_W=(heat/dt).tolist(),
                            imbalance_J=float(work_a.sum()+work_b.sum()-stored+old-dissipated)))
        if varying:
            history[-1].update(normal_N=endpoint_load.tolist(), loss_J=loss.tolist())
        if closure_m is not None:
            n0, n1 = normal[step:step+2]
            work = .5*(n0+n1)*fraction*(closure[step+1]-closure[step])
            work += normal_correction
            energy0, energy1 = .5*n0 @ (n0/kn), .5*n1 @ (n1/kn)
            row = history[-1]
            total_error = row["imbalance_J"]+work.sum()+energy0-energy1
            if shear_per_closure is not None:
                row["shear_transfer_J"] = normal_correction.tolist()
                row["imbalance_J"] += float(normal_correction.sum())
            row.update(contact_fraction=fraction.tolist(), normal_work_J=work.tolist(),
                       normal_stored_J=float(energy1), total_stored_J=float(stored+energy1),
                       total_imbalance_J=float(total_error))
        if contact_W_K is not None:
            history[-1]["contact_links"] = [
                [i, len(k)+j, float(weight)]
                for (i, j), weight in sorted(links.items()) if weight > 0]
        if drive_N_m is not None:
            history[-1].update(actual_a_m=actual.tolist(), drive_stored_J=float(drive_energy))
    result = dict(frame=frame, source=source, history=history)
    if closure_m is not None:
        result["contact_events"] = _events(t, closure)
        result["initial_normal_stored_J"] = float(.5*normal[0] @ (normal[0]/kn))
    if network is not None:
        from .thermal import solve as balance
        if not isinstance(network, dict) or {"times_s", "grid"} & network.keys():
            raise ValueError("use a nodal network, sliding supplies time")
        auxiliary = len(network.get("power_W", []))-len(k)-b.shape[1]
        if auxiliary < 0:
            raise ValueError("network.power_W needs all A nodes then all B nodes before auxiliary nodes")
        loads = [row["heat_a_W"] + row["heat_b_W"] + [0.]*auxiliary for row in history]
        thermal_inputs = network.copy()
        scheduled = np.asarray(thermal_inputs.pop("extra_power_W", np.zeros_like(loads)), float)
        if scheduled.shape != np.shape(loads) or not np.isfinite(scheduled).all():
            raise ValueError("network.extra_power_W requires one finite vector per sliding interval")
        loads = (loads + scheduled).tolist()
        if reversible_heat is not None:
            loads = (loads + reversible_heat/np.diff(t)[:, None]).tolist()
        if contact_W_K is None:
            result["thermal"] = balance(**thermal_inputs, times_s=(t-t[0]).tolist(), extra_power_W=loads)
        else:
            result["thermal"] = _moving_balance(thermal_inputs, t, loads, history)
        result["thermal"]["origin_s"] = float(t[0])
        result["energy"] = _energy(result, t, network, scheduled)
        if thermal_closure_m_K is not None:
            def replay(adjusted, reversible_heat=None):
                return _solve(frame, source, times_s, a_m, b_m, stiffness_N_m, friction=friction,
                             heat_to_a=heat_to_a, network=network, drive_N_m=drive_N_m,
                             contact_W_K=contact_W_K, contact_W_KN=contact_W_KN, closure_m=adjusted,
                             normal_stiffness_N_m=normal_stiffness_N_m,
                             shear_per_closure=shear_per_closure, reversible_heat=reversible_heat)

            if passive_tolerance_K is not None:
                from ._passive import iterate
                result["thermal_feedback"] = iterate(result, closure, thermal_closure_m_K, kn,
                                                       network, passive_tolerance_K,
                                                       feedback_iterations, replay)
                return result
            result["thermal_feedback"] = _feedback(result, closure, thermal_closure_m_K,
                                                    feedback_tolerance_m, feedback_iterations, replay)
    return result
