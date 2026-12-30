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
    velocity = speed+.5*dt*acc
    drag = C @ velocity
    residual = M @ acc+drag+K @ new+B.T @ force-load
    full = state["initial"].copy()
    full[free] = new
    info = dict(residual_N=float(max(abs(residual))),
                stop_N=float(force[~both].sum()), updates=update+1,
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
