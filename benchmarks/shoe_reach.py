"""Prepare a warm root with distributed actuation and vary each pulse separately."""
import argparse
import json

import numpy as np
from scipy.integrate import solve_ivp

from .shoe_absolute import absolute
from .shoe_face import heat_capacity, study
from .shoe_face_rates import rates
from .shoe_folds import dense_coupon
from .shoe_schedule import _contrasts, _run
from .shoe_tree import FAILURES


def actuator(target_K, duration_s, divisions=1, fraction=.5):
    """Return a time-only P1 volume source and the forward balance it drives."""
    if not 0 < duration_s < np.inf or not 0 <= fraction <= 1:
        raise ValueError("need positive preparation time and fraction in [0,1]")
    goal = np.asarray(target_K, float)
    if goal.shape != ((divisions+1)**3,) or not np.all(np.isfinite(goal) & (goal > 0)):
        raise ValueError("need one positive temperature per node")
    slope = (goal-300)/duration_s
    mechanics, P, volume, H = dense_coupon(nodal=True, divisions=divisions)
    mass = heat_capacity(P, volume, "consistent")/1e6
    C = (1-fraction)*heat_capacity(P, volume, "lumped")+fraction*1e6*mass

    def terms(rise):
        _, B, _, ds = mechanics(rise, nodal_tangent=True)
        effective = C + P.T @ ((volume*2e-5*(300+P@rise))[:, None]*ds)
        bath = B @ (20-rise)
        return effective, bath, H@rise-bath

    def density(t):
        # Invert on the prescribed path only. No state feedback in this control.
        effective, _, loss = terms(t*slope)
        return np.linalg.solve(mass, effective@slope+loss)

    def forward(t, y):
        effective, bath, loss = terms(y[:-2])
        external = mass@density(t)
        return np.r_[np.linalg.solve(effective, external-loss), external.sum(), bath.sum()]

    return density, forward


def prepare(target_K, duration_s=5., *, divisions=1, fraction=.5,
            method="DOP853", rtol=1e-9):
    """Replay from the detached uniform state, retaining both signed heat integrals."""
    if method not in ("DOP853", "Radau") or not 1e-12 <= rtol <= .01:
        raise ValueError("invalid integration settings")
    density, forward = actuator(target_K, duration_s, divisions, fraction)
    times = np.linspace(0., duration_s, 17)
    row = dict(times_s=times.tolist(), density_W_m3=[density(t).tolist() for t in times])
    result = solve_ivp(forward, (0., duration_s), np.zeros(len(target_K)+2),
                       method=method, t_eval=times, max_step=duration_s/16,
                       rtol=rtol, atol=rtol*.01)
    if not result.success:
        row["unresolved"] = result.message
        return row
    path = np.outer(np.asarray(target_K)-300, times/duration_s)
    row.update(end_K=(300+result.y[:-2, -1]).tolist(),
               max_sample_error_K=float(np.max(abs(result.y[:-2]-path))),
               external_J=result.y[-2, -1], bath_J=result.y[-1, -1],
               evaluations=result.nfev)
    return row


def pulse_times(hold_s, delays_s, widths_delta_s):
    if not len(delays_s) or len(delays_s) != len(widths_delta_s):
        raise ValueError("supply a delay and width change per cycle")
    times = [0.]
    for i, (d, w) in enumerate(zip(delays_s, widths_delta_s)):
        times.extend([(2*i+1)*hold_s+d-w/2, (2*i+2)*hold_s+d+w/2])
    times.append((2*len(delays_s)+1)*hold_s)
    if not np.all(np.isfinite(times)) or not np.all(np.diff(times) > 0):
        raise ValueError("require ordered, distinct, finite switches")
    return times


def compare(seed_K, divisions=1, fraction=.5, duration_s=5., hold_s=.00096,
            delays_s=(0., 2e-5, -2e-5), widths_delta_s=(0., -4e-5, 4e-5),
            method="DOP853", rtol=1e-9):
    moved = pulse_times(hold_s, delays_s, widths_delta_s)
    zero = [0.]*len(delays_s)
    nominal = pulse_times(hold_s, zero, zero)
    res = dict(branches={})
    rate, power, area = rates(divisions, consistent_fraction=fraction)(
        np.zeros((divisions+1)**3), 320.)
    res["bath_only_at_300_K"] = dict(rate_K_s=rate.tolist(), power_W=power, area_m2=area)
    search = res["search"] = absolute(seed_K, duration_s, divisions, fraction)
    for label in ("detached", "lower", "upper"):
        state = search["target"][label]
        branch = res["branches"][label] = {}
        if "end_K" not in state:
            branch["unresolved"] = state.get("unresolved", "missing target")
            continue
        try:
            prep = branch["preparation"] = prepare(
                state["end_K"], duration_s, divisions=divisions, fraction=fraction,
                method=method, rtol=rtol)
            if "end_K" in prep:
                branch["runs"] = _contrasts([
                    _run(prep["end_K"], times, hold_s/8, method, rtol, divisions, fraction,
                         delays_s=d, widths_delta_s=w)
                    for times, d, w in ((nominal, zero, zero),
                                        (moved, delays_s, widths_delta_s))])
        except FAILURES as exc:
            branch["unresolved"] = str(exc)
    return res


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--divisions", type=int, default=1)
    p.add_argument("--duration-s", type=float, default=5.)
    p.add_argument("--hold-s", type=float, default=.00096)
    p.add_argument("--fraction", type=float, default=.5)
    p.add_argument("--delays-s", nargs="+", type=float, default=[0., 2e-5, -2e-5])
    p.add_argument("--widths-delta-s", nargs="+", type=float, default=[0., -4e-5, 4e-5])
    p.add_argument("--method", choices=["DOP853", "Radau"], default="DOP853")
    p.add_argument("--rtol", type=float, default=1e-9)
    args = p.parse_args()
    seed = study()["trials"][2]
    output = dict(settings=vars(args), seed=seed)
    if "end_K" in seed:
        try:
            output.update(compare(seed["end_K"], **vars(args)))
        except FAILURES as exc:
            output["unresolved"] = str(exc)
    print(json.dumps(output, allow_nan=False))
