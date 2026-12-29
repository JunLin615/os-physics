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


def _driven(command, track, extension, k, cap, drive):
    """Equilibrate one spring-driven point on a piecewise affine moving track."""
    from scipy.optimize import brentq

    speed = command[1]-command[0]
    rates = track[1]-track[0]
    force = np.clip(k*extension, -cap, cap)
    start = command[0]-force/drive
    j = int(np.clip(np.searchsorted(track[0], start)-1, 0, len(rates)-2))
    if start < track[0, 0] or start > track[0, -1]:
        raise ValueError("B must cover driven A")
    if start == track[0, j+1] and speed > rates[j+1]:
        j += 1
    t = 0.
    path = []
    work_b = np.zeros_like(rates)
    heat = np.zeros_like(rates)
    residence = np.zeros_like(rates)
    work_a = slip = 0.
    while t < 1:
        if j < 0 or j >= len(rates)-1:
            raise ValueError("B must cover driven A")
        pair = slice(j, j+2)
        left, right = track[0, pair]+t*rates[pair]
        length = right-left
        f = np.clip((start-left)/length, 0., 1.)
        if not path:
            path.append(j)
        slope = rates[j+1]-rates[j]
        v = speed-rates[j]-slope*f
        # During sticking, x = command - F/drive and F' = k*(x'-v_B).
        # Thus speed-v_B evolves as v*(L/L0)^(-p). Sliding holds F fixed.
        sliding = force*np.sign(v) >= cap
        p = 1. if sliding else drive/(drive+k)
        q = slope/length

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
            return force if sliding else force+k*p*relative(u)

        duration = 1-t
        edge = 1 if v > 0 else 0
        crossing = (fraction(duration)-edge)*v > 0
        if crossing:
            duration = brentq(lambda u: fraction(u)-edge, 0., duration, xtol=1e-20)
        yielding = not sliding and abs(traction(duration)) > cap
        if yielding:
            duration = brentq(lambda u: traction(u)-np.sign(v)*cap, 0., duration, xtol=1e-20)
            crossing = False
        u = (_X+1)*duration/2
        w = _W*duration/2
        shape = np.array([1-fraction(u), fraction(u)])
        residence[pair] += shape @ w
        weighted = w*traction(u)
        work_a += speed*weighted.sum()
        work_b[pair] -= rates[pair]*(shape @ weighted)
        if sliding:
            ds = abs(relative(duration))
            slip += ds
            weights = w/(1+q*u)
            heat[pair] += cap*ds*(shape @ weights)/weights.sum()
        force = np.sign(v)*cap if yielding else traction(duration)
        f_end = np.clip(fraction(duration), 0., 1.)
        t += duration
        if crossing and t < 1:
            node = j+edge
            start = track[0, node]+t*rates[node]
            j += 2*edge-1
            path.append(j)
        elif yielding:
            start = command[0]+t*speed-force/drive
        else:
            break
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


def solve(frame, source, times_s, a_m, b_m, stiffness_N_m, normal_N, friction, heat_to_a, network=None,
          drive_N_m=None, contact_W_K=None):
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
    for values in (k, normal):
        if values.shape != a[0].shape or not np.isfinite(values).all() or min(values) <= 0:
            raise ValueError("positive stiffness and normal force per A point required")
    if (not np.isfinite([friction, heat_to_a]).all() or friction < 0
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
    limit = friction*normal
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
        paths = []
        links = {}
        for i, pos in enumerate(x.T):
            if drive_N_m is not None:
                springs[i], slip[i], work_a[i], wb, energy, path, forces, residence = _driven(
                    pos, y, springs[i], k[i], limit[i], drive[i])
                if contact_W_K is not None:
                    for j in np.flatnonzero(residence > 0):
                        links[i, int(j)] = residence[j]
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
        dissipated = limit @ slip
        history.append(dict(time_s=float(t[step+1]), segments=paths, extension_m=springs.tolist(),
                            slip_m=slip.tolist(), reaction_a_N=(-k*springs).tolist(),
                            reaction_b_N=reaction.tolist(), work_a_J=work_a.tolist(),
                            work_b_J=work_b.tolist(), stored_J=float(stored),
                            dissipated_J=float(dissipated), heat_a_W=(heat_to_a*limit*slip/dt).tolist(),
                            heat_b_W=(heat/dt).tolist(),
                            imbalance_J=float(work_a.sum()+work_b.sum()-stored+old-dissipated)))
        if contact_W_K is not None:
            history[-1]["contact_links"] = [
                [i, len(k)+j, float(conductance[i]*weight)]
                for (i, j), weight in sorted(links.items()) if conductance[i]*weight > 0]
        if drive_N_m is not None:
            history[-1].update(actual_a_m=actual.tolist(), drive_stored_J=float(drive_energy))
    result = dict(frame=frame, source=source, history=history)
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
