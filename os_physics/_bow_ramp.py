"""Linear tangential foundation ramp with cumulative energy accounting."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve


def integrate(case, duration_us, *, feedback, thermal_degree, lateral_degree, rtol,
              assembly, reference, damping, ends_us, observe=None, vertical=0):
    """Integrate in microseconds relative to the initial equilibrium."""
    if not np.isfinite(duration_us) or duration_us < 0:
        raise ValueError("nonnegative finite switch duration in microseconds required")
    M, old, new, B, C, G, sensor = assembly(case, thermal_degree, lateral_degree)
    initial = np.r_[case["delta_K"], np.zeros(len(C)-2)]
    start = solve(old, B @ initial, assume_a="pos")
    change = new-old
    n = len(start)
    x, v, t = slice(0, n), slice(n, 2*n), slice(2*n, 2*n+len(C))
    # 10 nm, 0.01 m/s, mK, microradian microseconds, microjoules.
    # Optional patch temperature integrals in mK microseconds.
    integrals = slice(t.stop, t.stop+(0 if observe is None else len(observe.rows)))
    # With one common temperature trajectory, the mechanical response
    # to its increments is linear even during the stiffness ramp.
    terms = {}
    if vertical:
        terms = dict(face_linear=slice(2), interior=slice(2, vertical),
                     lateral=slice(vertical, len(C)))
    driven = slice(integrals.stop, integrals.stop+len(terms)*(2*n+1))
    state = np.zeros(driven.stop+3)
    if not duration_us:
        state[-2] = .5e6*start @ change @ start
    stiffness = 1e-12*solve(M, old, assume_a="pos")
    shift = 1e-12*solve(M, change, assume_a="pos")
    thermal = 1e-7*solve(M, B, assume_a="pos")
    cooling = 1e-6*solve(C, G, assume_a="pos")
    pumping = 1e-5*reference*solve(C, B.T, assume_a="pos")

    def fraction(time):
        return min(time/duration_us, 1.) if duration_us else 1.

    def stored(time, y):
        u = start + y[x]*1e-8
        # Potential change includes the constant thermal preload.
        return .5*(1e-16*y[x] @ old @ y[x] + fraction(time)*u @ change @ u
                   + 1e-4*y[v] @ M @ y[v] + 1e-6*y[t] @ C @ y[t]/reference)

    def rhs(time, y):
        rate = np.empty_like(y)
        u = start + y[x]*1e-8
        rate[x] = y[v]
        rate[v] = thermal @ y[t] - stiffness @ y[x] - (1e-6*damping)*y[v] - fraction(time)*(shift @ (u*1e8))
        rate[t] = -cooling @ y[t]
        if feedback:
            rate[t] -= pumping @ y[v]
        if observe is not None:
            rate[integrals] = observe.rows @ y[t]
        if terms:
            for cols, z, dz in zip(terms.values(), y[driven].reshape(-1, 2*n+1),
                                   rate[driven].reshape(-1, 2*n+1), strict=True):
                dz[x] = z[v]
                dz[v] = (thermal[:, cols] @ y[t][cols] - stiffness @ z[x]
                         - (1e-6*damping)*z[v] - fraction(time)*(shift @ z[x]))
                dz[-1] = .01*sensor @ z[x]
        rate[-3] = .01*sensor @ y[x]
        rate[-2] = .5e6*u @ change @ u/duration_us if moving else 0.
        rate[-1] = (1e-4*damping)*y[v] @ M @ y[v] + 1e-6*y[t] @ G @ y[t]/reference
        return rate

    windows = []
    left = 0.
    for right in ends_us:
        state[integrals] = 0.
        if terms:
            state[driven].reshape(-1, 2*n+1)[:, -1] = 0.
        state[-3] = 0.
        a = left
        for b in ([duration_us, right] if left < duration_us < right else [right]):
            moving = a < duration_us
            result = solve_ivp(rhs, (a, b), state, method="DOP853", t_eval=[b],
                               rtol=rtol, atol=rtol*1e-3)
            if not result.success:
                raise ArithmeticError(result.message)
            state = result.y[:, -1]
            a = b
        work, loss = state[-2:]*1e-6
        energy = stored(right, state)
        windows.append(dict(window_us=[left, right], mean_change_rad=state[-3]*1e-6/(right-left),
                            work_J=work, dissipation_J=loss, stored_change_J=energy,
                            balance_J=energy+loss-work, end_delta_K=(state[t][:2]*.001).tolist()))
        if terms:
            means = state[driven].reshape(-1, 2*n+1)[:, -1]*1e-6/(right-left)
            windows[-1]["feedback_terms_rad"] = dict(zip(terms, means.tolist(), strict=True))
        if observe is not None:
            windows[-1]["end_patch_delta_K"] = observe(state[t]*.001)
            windows[-1]["mean_patch_delta_K"] = observe.pack(state[integrals]*.001/(right-left))
        if lateral_degree:
            center = np.polynomial.legendre.legvander([0.], lateral_degree)[0, ::2]
            coeff = state[t].reshape(-1, thermal_degree+1)[:, :2]
            windows[-1]["end_center_delta_K"] = (.001*np.kron(center, center) @ coeff).tolist()
        left = right
    final = solve(new, B @ initial, assume_a="pos")
    return dict(initial_rad=float(sensor @ start), final_static_rad=float(sensor @ final),
                windows=windows)
