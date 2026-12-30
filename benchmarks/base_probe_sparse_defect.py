"""Bound patch errors without assuming exact retained modes or a spectral cut."""
import argparse
import json

import numpy as np



def estimate(M, K, solve_m, solve_k, r, F, times, lam, B, g, x, y, alpha, beta, widths):
    """Use energy and integrated balance for approximate modes and static ramps."""
    if (np.any(F[:, 0]) or np.any(g[0]) or alpha < 0 or beta < 0 or
            np.any(lam <= 0) or np.any(widths <= 0) or np.any(np.diff(times) <= 0)):
        raise ValueError("require zero starting drive, passive damping and positive frequencies and windows")

    def norm(A, solve):
        return np.sqrt(np.sum(A*solve(A), axis=0))

    def mass(A):
        return np.sqrt(np.sum(A*(M @ A), axis=0))

    c = r @ B
    residual = K @ B-(M @ B)*lam
    dual_m = norm(residual, solve_m)
    dual_k = norm(residual, solve_k)
    variation = abs(g[0])+abs(np.diff(g, axis=0)).sum(axis=0)
    end = times[-1]-times[0]
    compliance = norm(r, solve_k)
    modal = compliance*end*(dual_m @ ((2/lam+beta/np.sqrt(lam))*variation))

    # For each slope jump at a knot, approximate the particular solution
    # by x*t-y. Its missing initial conditions are restored below.
    missing = F-M @ (B @ g.T)
    linear = K @ x
    constant = (alpha*(M @ x)+beta*linear)-K @ y
    errors = []
    for i, dt in enumerate(np.diff(times)):
        a = times[i]-times[:i+1]
        bias = constant[:, :i+1].sum(axis=1)
        ends = missing[:, i:i+2]-bias[:, None]-linear[:, :i+1] @ np.column_stack((a, a+dt))
        errors.append(dt*norm(ends, solve_m).mean())
    forcing = compliance*sum(errors)

    # Homogeneous correction h(0)=y, h'(0)=-x. Its energy never grows.
    energy = np.sqrt(mass(x)**2+np.sum(y*(K @ y), axis=0))
    # Test its equation with B. Even if B is not M-orthonormal,
    # z=B.T M h is a diagonal oscillator driven by -R.T(h+beta*h').
    z0, v0 = B.T @ (M @ y), -B.T @ (M @ x)
    initial = np.sqrt(z0**2+v0**2/lam[:, None])
    duration = times[-1]-times[:-1]
    leaked = abs(c) @ (initial+np.outer((dual_k+beta*dual_m)/np.sqrt(lam), duration*energy))

    # Remaining readout w. K integral(h) = -delta(M h' + C h).
    w = r-M @ (B @ c)
    u = solve_k(w)
    Cu = alpha*(M @ u)+beta*w
    boundary = np.hypot(mass(u), norm(Cu, solve_k))
    factor = np.minimum(norm(w, solve_k), 2*boundary/widths)
    remainder = factor*energy.sum()
    total = forcing+modal+leaked.sum()+remainder
    if not np.isfinite(total).all():
        raise ArithmeticError("nonfinite patch estimate")
    return dict(force_m=float(forcing), modal_m=float(modal), leakage_m=float(leaked.sum()),
                homogeneous_m=remainder.tolist(), total_m=total.tolist())


if __name__ == "__main__":
    from .base_probe_sparse_patch import study

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, nargs="+", default=[2, 3, 4])
    parser.add_argument("--count", type=int, default=128)
    args = parser.parse_args()
    for n in args.n:
        try:
            result = study(n, args.count, offsets=(.03707,), defect=True)
        except (ValueError, ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
            result = dict(n=n, unresolved=str(exc))
        print(json.dumps(result, allow_nan=False), flush=True)
