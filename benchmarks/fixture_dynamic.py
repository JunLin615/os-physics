"""Dynamic stop forces under interpolated thermal loads and stiffness."""
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve


def history(state, frames, density, duration, subdivisions, *, max_updates=16):
    """Newmark average acceleration, contact reclassified at every endpoint."""
    if (type(subdivisions) is not int or subdivisions < 1 or not frames
            or not 0 < density < np.inf or not 0 < duration < np.inf
            or type(max_updates) is not int or max_updates < 1):
        raise ValueError("positive times, density and counts required")
    dt = duration/(len(frames)*subdivisions)
    c = (dt/2)**2
    free = state["free"]
    B = state["B"][:, free]
    M = density*state["volume"][free][:, free]
    u = state["initial"][free].copy()
    v = np.zeros_like(u)
    a = v.copy()
    gap, k, both = (state[key] for key in ("gaps", "springs", "bilateral"))
    start = state
    active = state["active"]
    for end in frames:
        for j in range(1, subdivisions+1):
            f = j/subdivisions
            K = ((1-f)*start["bulk"]+f*end["bulk"])[free][:, free]
            load = ((1-f)*start["force"]+f*end["force"])[free]
            trial = u+dt*v+c*a
            rhs = load-K @ trial
            penetration = B @ trial-gap
            for update in range(max_updates):
                linear = B.T @ diags(k*active)
                matrix = M+c*(K+linear @ B)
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
            residual = M @ acc+K @ new+B.T @ force-load
            v += .5*dt*(a+acc)
            a, u = acc, new
            full = state["initial"].copy()
            full[free] = u
            yield full, dict(residual_N=float(max(abs(residual))),
                             stop_N=float(force[~both].sum()), updates=update+1,
                             changed=int(np.count_nonzero(active != state["active"])))
        start = end
