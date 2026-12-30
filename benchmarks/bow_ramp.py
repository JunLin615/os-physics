"""Finite tangential spring swaps under a maintained temperature gradient."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve

from .bow_transient import matrices, transient


def ramp(case, duration_us, *, feedback=True, thermal_degree=6, lateral_degree=0, rtol=1e-9,
         assembly=matrices):
    """Integrate in microseconds relative to the initial equilibrium."""
    if not np.isfinite(duration_us) or duration_us < 0:
        raise ValueError("nonnegative finite switch duration in microseconds required")
    M, old, new, B, C, G, sensor = assembly(case, thermal_degree, lateral_degree)
    initial = np.r_[case["delta_K"], np.zeros(len(C)-2)]
    start = solve(old, B @ initial, assume_a="pos")
    change = new-old
    reference = 293.15
    n = len(start)
    x, v, t = slice(0, n), slice(n, 2*n), slice(2*n, 2*n+len(C))
    # 10 nm, 0.01 m/s, mK, microradian microseconds, microjoules.
    state = np.zeros(2*n+len(C)+3)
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
        rate[v] = thermal @ y[t] - stiffness @ y[x] - y[v] - fraction(time)*(shift @ (u*1e8))
        rate[t] = -cooling @ y[t]
        if feedback:
            rate[t] -= pumping @ y[v]
        rate[-3] = .01*sensor @ y[x]
        rate[-2] = .5e6*u @ change @ u/duration_us if moving else 0.
        rate[-1] = 100.*y[v] @ M @ y[v] + 1e-6*y[t] @ G @ y[t]/reference
        return rate

    windows = []
    left = 0.
    for right in (.25, 1., 4.):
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
        if lateral_degree:
            center = np.polynomial.legendre.legvander([0.], lateral_degree)[0, ::2]
            coeff = state[t].reshape(-1, thermal_degree+1)[:, :2]
            windows[-1]["end_center_delta_K"] = (.001*np.kron(center, center) @ coeff).tolist()
        left = right
    return windows


def study(p, duration_us):
    case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
    case["degree"] = p
    out = dict(degree=p, thermal_degree=6, duration_us=duration_us)
    for key in ("frozen", "coupled"):
        args = dict(feedback=key=="coupled", thermal_degree=6)
        rows = ramp(case, duration_us, **args)
        check = (ramp(case, duration_us, rtol=1e-10, **args) if duration_us
                 else transient(case, **args)["windows"])
        out[key] = rows
        out[key+"_max_difference_rad"] = max(abs(a["mean_change_rad"]-b["mean_change_rad"])
                                             for a, b in zip(rows, check, strict=True))
    out["feedback_rad"] = [b["mean_change_rad"]-a["mean_change_rad"]
                           for a, b in zip(out["frozen"], out["coupled"], strict=True)]
    return out


if __name__ == "__main__":
    print(json.dumps([study(p, d) for p in (3, 4) for d in (0., .125, .5, 2.)],
                     indent=2, allow_nan=False))
