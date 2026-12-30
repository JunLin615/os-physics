"""Dynamic stop forces under interpolated thermal loads and stiffness."""
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve


def rest(state):
    """Start from static equilibrium at zero velocity and acceleration."""
    u = state["initial"][state["free"]].copy()
    return u, np.zeros_like(u), np.zeros_like(u), state["active"]


def excursions(start, end, rate, bilateral):
    """Count same-side endpoints hiding a crossing under linear velocity.

    Gap penetration at normalized time s equals start + rate*s + q*s²,
    with rate the starting velocity times the step duration.
    """
    q = end-start-rate
    s = np.divide(-.5*rate, q, out=np.zeros_like(q, dtype=float), where=q != 0)
    inside = (s > 0) & (s < 1) & ~bilateral
    extreme = start+.5*rate*s
    return int(np.count_nonzero(inside & ((start > 0) == (end > 0))
                                & ((start > 0) != (extreme > 0))))


def advance(state, previous, frame, density, dt, *, max_updates=16,
            alpha_per_s=0., beta_s=0.):
    """Trial step without changing previous. Rayleigh damping excludes stops."""
    if (not 0 < density < np.inf or not 0 < dt < np.inf
            or not 0 <= alpha_per_s < np.inf or not 0 <= beta_s < np.inf
            or type(max_updates) is not int or max_updates < 1):
        raise ValueError("positive density, step, count and nonnegative damping required")
    c = (dt/2)**2
    free = state["free"]
    B = state["B"][:, free]
    M = density*state["volume"][free][:, free]
    u, v, a, active = previous
    gap, k, both = (state[key] for key in ("gaps", "springs", "bilateral"))
    K = frame["bulk"][free][:, free]
    C = alpha_per_s*M+beta_s*K
    load = frame["force"][free]
    trial = u+dt*v+c*a
    speed = v+.5*dt*a
    rhs = load-K @ trial-C @ speed
    penetration = B @ trial-gap
    if "cut_law" in state:
        from .fixture_pressure import equilibrium
        support = B.T @ diags(k*both)
        matrix = M+.5*dt*C+c*(K+support @ B)
        acc, _, residual, stop, count = equilibrium(
            state["cut_law"], matrix, rhs-support @ penetration, trial, c,
            a, max_updates, state["tolerance_N"])
        new = trial+c*acc
        d = B @ new-gap
        active = both | (d > 0)
    else:
        for update in range(max_updates):
            linear = B.T @ diags(k*active)
            matrix = M+.5*dt*C+c*(K+linear @ B)
            acc = spsolve(matrix.tocsc(), rhs-linear @ penetration,
                          permc_spec="MMD_AT_PLUS_A")
            if not np.all(np.isfinite(acc)):
                raise ArithmeticError("invalid dynamic solution")
            new = trial+c*acc
            d = B @ new-gap
            current = both | (d > 0)
            if np.array_equal(current, active):
                break
            active = current
        else:
            raise ArithmeticError("unresolved active set")
        force = k*active*d
        count = update+1
        stop = force[~both].sum()
    velocity = speed+.5*dt*acc
    drag = C @ velocity
    if "cut_law" not in state:
        residual = M @ acc+drag+K @ new+B.T @ force-load
    full = state["initial"].copy()
    full[free] = new
    info = dict(residual_N=float(max(abs(residual))),
                stop_N=float(stop), updates=count,
                changed=int(np.count_nonzero(active != state["active"])),
                switched=int(np.count_nonzero(active != previous[3])),
                interior_excursions=excursions(B @ u-gap, d, dt*(B @ v), both),
                damping_W=float(velocity @ drag))
    return (new, velocity, acc, active), full, info


def history(state, frames, density, duration, subdivisions, *, max_updates=16,
            alpha_per_s=0., beta_s=0.):
    """Newmark average acceleration, contact reclassified at every endpoint."""
    if (type(subdivisions) is not int or subdivisions < 1 or not frames
            or not 0 < duration < np.inf):
        raise ValueError("positive duration and counts required")
    dt = duration/(len(frames)*subdivisions)
    previous = rest(state)
    start = state
    for end in frames:
        for j in range(1, subdivisions+1):
            f = j/subdivisions
            frame = {key: (1-f)*start[key]+f*end[key] for key in ("bulk", "force")}
            previous, full, info = advance(state, previous, frame, density, dt,
                                           max_updates=max_updates, alpha_per_s=alpha_per_s,
                                           beta_s=beta_s)
            yield full, info
        start = end


def exposure(rows, start_s, end_s):
    """Integrate a clipped window of the linear-velocity Newmark interpolant.

    Use sampled angles as segment anchors. Report the maximum mismatch
    between predicted and sampled right endpoints separately.
    """
    t, angle, rate = np.array([[row[key] for key in ("time_s", "tilt_nrad", "tilt_rate_nrad_s")]
                               for row in rows], dtype=float).reshape(-1, 3).T
    if (len(rows) < 2 or not np.isfinite([t, angle, rate]).all()
            or not (np.diff(t) > 0).all() or not t[0] <= start_s < end_s <= t[-1]):
        raise ValueError("expected finite ordered samples covering the entire exposure")
    area = mismatch = 0.
    bounds = []
    for i, h in enumerate(np.diff(t)):
        a, b = max(start_s, t[i])-t[i], min(end_s, t[i+1])-t[i]
        if b <= a:
            continue
        u, v = angle[i], rate[i]
        half_acc = .5*(rate[i+1]-v)/h
        mismatch = max(mismatch, abs((u-angle[i+1])+h*(v+h*half_acc)))
        mid = .5*(a+b)
        area += (b-a)*(u+mid*v+half_acc*(mid**2+(b-a)**2/12))
        for x in (a, b):
            bounds.append(u+x*(v+half_acc*x))
        if half_acc and a < -v/(2*half_acc) < b:
            bounds.append(u-.25*v*v/half_acc)
    return dict(start_s=start_s, end_s=end_s, mean_nrad=area/(end_s-start_s),
                min_nrad=min(bounds), max_nrad=max(bounds),
                endpoint_mismatch_nrad=mismatch)


def vertical(state, current, density, stop_N=None):
    """Vertical momentum and bilateral forces for the free-z fixture only."""
    free = state["free"]
    z = free % 3 == 2
    if z.sum()*3 != len(state["initial"]):
        raise ValueError("vertical momentum requires free vertical motion")
    u, v, _, _ = current
    B = state["B"][:, free]
    if not np.allclose(B @ z.astype(float), -1., atol=1.e-13, rtol=0.):
        raise ValueError("expected downward fixture normals")
    mass = density*state["volume"][free][:, free]
    both = state["bilateral"]
    k = state["springs"]
    gap = B @ u-state["gaps"]
    if stop_N is None:
        if "cut_law" in state:
            stop_N = state["initial_stop_N"]
        else:
            stop_N = k[~both] @ gap[~both].clip(min=0)
    return dict(momentum_Ns=(mass @ v)[z].sum(), shoe_N=stop_N,
                supports_N=k[both] @ gap[both], supports_rate_N_s=k[both] @ (B @ v)[both])


def balance(start, end, dt, alpha_per_s, impulse):
    """Compare endpoint balance with the same interpolant used for impulse."""
    p0, p1 = start["momentum_Ns"], end["momentum_Ns"]
    a, b = start["supports_N"], end["supports_N"]
    drag = alpha_per_s*dt*.5*(p0+p1)
    samples = dt*.5*(a+b+start["shoe_N"]+end["shoe_N"])
    supports = dt*(a+(b-a)/3+dt*start["supports_rate_N_s"]/6)
    deficit = p1-p0+drag-supports
    return dict(endpoint_residual_Ns=p1-p0+drag-samples, support_impulse_Ns=supports,
                drag_loss_Ns=drag, interpolated_residual_Ns=[
                    deficit-impulse["upper_Ns"], deficit-impulse["lower_Ns"]])


def defect(rows, tolerance_N=None):
    """Bound the largest step-mean imbalance without cancellation across steps."""
    if len(rows) < 2 or (tolerance_N is not None and not 0 <= tolerance_N < np.inf):
        raise ValueError("expected a complete step and nonnegative force tolerance")
    result = dict(absolute_sum_Ns=[0., 0.], net_Ns=[0., 0.], peak_step_mean_N=[0., 0.],
                  peak_steps=[1, 1], max_endpoint_N=0.)
    for i, (start, end) in enumerate(zip(rows, rows[1:]), 1):
        dt = end["time_s"]-start["time_s"]
        row = end["balance"]
        lo, hi = row["interpolated_residual_Ns"]
        value = abs(row["endpoint_residual_Ns"])
        if not (0 < dt < np.inf and -np.inf < lo <= hi < np.inf and value < np.inf):
            raise ValueError("expected increasing times and finite ordered impulses")
        result["max_endpoint_N"] = max(result["max_endpoint_N"], value/dt)
        bounds = max(lo, -hi, 0.), max(-lo, hi)
        for j in (0, 1):
            result["net_Ns"][j] += (lo, hi)[j]
            result["absolute_sum_Ns"][j] += bounds[j]
            if bounds[j]/dt > result["peak_step_mean_N"][j]:
                result["peak_step_mean_N"][j] = bounds[j]/dt
                result["peak_steps"][j] = i
    if tolerance_N is not None:
        lo, hi = result["peak_step_mean_N"]
        result.update(tolerance_N=tolerance_N, status="within" if hi <= tolerance_N else
                      "outside" if lo > tolerance_N else "unresolved")
    return result
