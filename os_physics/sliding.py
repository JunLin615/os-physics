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


def _driven(command, track, extension, k, caps, drive):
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
        residence[pair] += shape @ w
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
        step = dict(network, initial_K=temperatures[-1], links=links)
        result = balance(**step, times_s=[0., float(dt)], extra_power_W=[load])
        temperatures.append(result["temperature_K"])
        iterations.extend(result["iterations"])
        intervals.extend(result["intervals"])
        peak = max(peak, result["residual_W"])
        factors += result["factorizations"]
        begin = len(network.get("links", []))
        row["contact_W"] = result["link_W"][begin:len(links)]
    result.update(history_K=temperatures, iterations=iterations, intervals=intervals,
                  times_s=(times-times[0]).tolist(), factorizations=factors, residual_W=peak)
    return result


def solve(frame, source, times_s, a_m, b_m, stiffness_N_m, normal_N=None, friction=None, heat_to_a=None, network=None,
          drive_N_m=None, contact_W_K=None, closure_m=None, normal_stiffness_N_m=None):
    """Map axial positions or compliant drive commands to nodal reactions and interval heat."""
    if not all(isinstance(v, str) and v.strip() for v in (frame, source)):
        raise ValueError("provide frame with axis and source")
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
    if drive_N_m is not None:
        drive = np.asarray(drive_N_m, float)
        if drive.shape != k.shape or not np.isfinite(drive).all() or min(drive) <= 0:
            raise ValueError("positive drive_N_m required per A point")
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
                springs[i], slip[i], work_a[i], wb, energy, path, forces, residence = _driven(
                    pos, track, springs[i], k[i], caps[step:step+2, i],
                    np.inf if drive_N_m is None else drive[i])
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
                    for node, weight in enumerate(residence, j):
                        links[i, node] = links.get((i, node), 0.)+(hi-lo)*weight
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
            history[-1].update(normal_N=normal[step+1].tolist(), loss_J=loss.tolist())
        if closure_m is not None:
            n0, n1 = normal[step:step+2]
            work = .5*(n0+n1)*fraction*(closure[step+1]-closure[step])
            energy0, energy1 = .5*n0 @ (n0/kn), .5*n1 @ (n1/kn)
            row = history[-1]
            row.update(contact_fraction=fraction.tolist(), normal_work_J=work.tolist(),
                       normal_stored_J=float(energy1), total_stored_J=float(stored+energy1),
                       total_imbalance_J=float(row["imbalance_J"]+work.sum()+energy0-energy1))
        if contact_W_K is not None:
            history[-1]["contact_links"] = [
                [i, len(k)+j, float(conductance[i]*weight)]
                for (i, j), weight in sorted(links.items()) if conductance[i]*weight > 0]
        if drive_N_m is not None:
            history[-1].update(actual_a_m=actual.tolist(), drive_stored_J=float(drive_energy))
    result = dict(frame=frame, source=source, history=history)
    if closure_m is not None:
        result["initial_normal_stored_J"] = float(.5*normal[0] @ (normal[0]/kn))
    if network is not None:
        from .thermal import solve as balance
        if not isinstance(network, dict) or {"times_s", "extra_power_W", "grid"} & network.keys():
            raise ValueError("use a nodal network, sliding supplies time and interval loads")
        loads = [row["heat_a_W"] + row["heat_b_W"] for row in history]
        if contact_W_K is None:
            result["thermal"] = balance(**network, times_s=(t-t[0]).tolist(), extra_power_W=loads)
        else:
            result["thermal"] = _moving_balance(network, t, loads, history)
        result["thermal"]["origin_s"] = float(t[0])
    return result
