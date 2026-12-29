"""Adaptive continuous suffix from each discrete warm-shoe branch."""
import json
from math import log1p

from scipy.integrate import solve_ivp

from .shoe_rejections import audit as discrete


def suffix(start_K, start_s, rtol=1e-10):
    """Uniform bar through 1 s. Heat excludes the entire implicit prefix."""
    if not (300 <= start_K <= 320 and 0 <= start_s <= 1 and 1e-13 <= rtol <= 1e-4):
        raise ValueError("use 300–320 K, 0–1 s and relative tolerance 1e-13 to 1e-4")
    slope = .4e-6/(1/5e8+1/3.5e8)
    s = .4e-6*slope

    def rate(t, state):
        temp = 300.+state[0]
        force = slope*max(0., temp-305.)
        flow = .01*force*(temp-320.)
        capacity = 2.-s*temp if temp > 305. else 2.
        return [-flow/capacity, flow]

    times, end, heat = [start_s], start_K, 0.
    if start_s < 1.:
        sol = solve_ivp(rate, (start_s, 1.), [start_K-300., 0.], method="DOP853",
                        rtol=rtol, atol=rtol*.01)
        if not sol.success:
            raise RuntimeError(sol.message)
        times, end, heat = sol.t.tolist(), float(300.+sol.y[0,-1]), float(sol.y[1,-1])
    row = dict(start_K=start_K, times_s=times, final_K=end, heat_J=heat)
    if 305. < start_K < 320.:
        if not start_K <= end < 320.:
            raise RuntimeError("continuous heating left the open equilibrium interval")
        # Separate variables and integrate the effective heat capacity exactly.
        rise = end-start_K
        elapsed = ((2.-305*s)*log1p(rise/(start_K-305.))
                   -(2.-320*s)*log1p(-rise/(320.-start_K)))/(.15*slope)
        row.update(time_residual_s=elapsed-(1.-start_s),
                   heat_residual_J=heat+rise*(2.-s*(start_K+end)/2))
    else:
        row.update(equilibrium_error_K=end-start_K, heat_residual_J=heat)
    return row


def audit(rtol=1e-10, **settings):
    report = discrete(**settings)
    report.update(rtol=rtol, continuous=suffix(300., 0., rtol))
    for attempt in report["run"]["attempts"]:
        for root in attempt["roots"]:
            try:
                tail = suffix(root["temperature_K"], attempt["span_s"][1], rtol)
            except (ValueError, RuntimeError) as exc:
                root["adaptive_unresolved"] = str(exc)
                continue
            root["adaptive"] = tail
            if report["run"]["complete"]:
                total = attempt["prefix_heat_J"]+root["heat_J"]+tail["heat_J"]
                tail.update(total_heat_J=total, final_change_K=tail["final_K"]-report["final_K"],
                            total_change_J=total-report["selected_heat_J"])
                for path in root["paths"]:
                    path.update(minus_adaptive_K=path["temperature_K"][-1]-tail["final_K"],
                                minus_adaptive_J=path["heat_J"]-root["heat_J"]-tail["heat_J"])
    return report


if __name__ == "__main__":
    for options in ({}, dict(rtol=1e-7), dict(iterations=2)):
        print(json.dumps(audit(**options), allow_nan=False))
