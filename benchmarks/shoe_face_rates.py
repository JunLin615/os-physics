"""Integrate the untied coupon in continuous time from each discrete initial root."""
import json

import numpy as np
from scipy.integrate import solve_ivp

from .shoe_face import study, heat_capacity
from .shoe_folds import dense_coupon
from .shoe_tree import FAILURES


def rates(divisions=1, *, scheme="lumped", consistent_fraction=None, tolerance_N=1e-10,
          heater_W=None, volumetric_J_m3K=1e6, heater_end_W=None):
    mechanics, P, volume, H = dense_coupon(nodal=True, divisions=divisions, tolerance_N=tolerance_N)
    capacity = heat_capacity(P, volume, scheme)
    if consistent_fraction is not None:
        if scheme != "lumped" or not 0 <= consistent_fraction <= 1:
            raise ValueError("use fraction in [0,1] with the default scheme")
        capacity += consistent_fraction*(heat_capacity(P, volume, "consistent")-capacity)

    if not 0 < volumetric_J_m3K < np.inf:
        raise ValueError("finite positive volumetric sensible heat capacity required")
    capacity *= volumetric_J_m3K/1e6
    source = np.zeros(len(capacity)) if heater_W is None else np.array(heater_W, float)
    if source.shape != (len(capacity),) or not np.all(np.isfinite(source) & (source >= 0)):
        raise ValueError("one finite nonnegative heater load per node required")

    end = source if heater_end_W is None else np.asarray(heater_end_W, float)
    if end.shape != source.shape or not np.all(np.isfinite(end) & (end >= 0)):
        raise ValueError("one finite nonnegative final heater load per node required")

    def evaluate(rise, bath, fraction=0.):
        _, B, area, ds = mechanics(rise, nodal_tangent=True)
        # Reversible work uses absolute element temperature times stress rate.
        weights = volume*2e-5*(300+P @ rise)
        effective = capacity + P.T @ (weights[:, None]*ds)
        heat = B @ (bath-300-rise)
        load = source if heater_end_W is None else (1-fraction)*source+fraction*end
        rate = np.linalg.solve(effective, heat-H @ rise+load)
        return rate, heat.sum(), area

    return evaluate


def integrate(initial_K, rtol=1e-7, *, divisions=1, scheme="lumped", observe=None,
              tolerance_N=1e-10, max_step_s=np.inf, consistent_fraction=None,
              baths_K=(290., 320., 290.), hold_s=.25, completed=None, method="DOP853",
              heater_W=None, volumetric_J_m3K=1e6, heater_end_W=None):
    """Repeat a constant or linear heater per hold. cumulative_inward_J counts bath heat alone."""
    evaluate = rates(divisions, scheme=scheme, tolerance_N=tolerance_N,
                     consistent_fraction=consistent_fraction, heater_W=heater_W, heater_end_W=heater_end_W,
                     volumetric_J_m3K=volumetric_J_m3K)
    start = np.asarray(initial_K, float)-300
    if start.shape != ((divisions+1)**3,) or not np.all(np.isfinite(start) & (start > -300)):
        raise ValueError("one positive temperature required per node")
    if not 1e-12 <= rtol <= .01:
        raise ValueError("relative tolerance outside study range")
    y = np.r_[start, 0.]
    rows = []
    durations = np.asarray(hold_s, float)
    if durations.ndim == 0:
        durations = np.full(len(baths_K), durations)
    if (not len(baths_K) or any(not 0 < b < np.inf for b in baths_K)
            or durations.shape != (len(baths_K),)
            or not np.all(np.isfinite(durations) & (durations > 0))):
        raise ValueError("positive finite baths and hold duration required")
    for bath, duration in zip(baths_K, durations):
        def rhs(t, state):
            if heater_end_W is None:
                rate, power, _ = evaluate(state[:-1], bath)
            else:
                rate, power, _ = evaluate(state[:-1], bath, t/duration)
            return np.r_[rate, power]
        result = solve_ivp(rhs, (0., float(duration)), y, method=method, rtol=rtol, atol=rtol*.01,
                           dense_output=observe is not None, max_step=max_step_s)
        if not result.success:
            raise RuntimeError(result.message)
        if observe is not None:
            observe(result.sol)
        y = result.y[:, -1]
        area = evaluate(y[:-1], bath)[2]
        rows.append(dict(bath_K=bath, end_K=(300+y[:-1]).tolist(), evaluations=result.nfev,
                         area_m2=area, cumulative_inward_J=y[-1]))
        if completed is not None:
            completed(rows[-1])
    return rows


if __name__ == "__main__":
    for trial in study()["trials"]:
        for tol in (1e-6, 1e-9):
            row = dict(initial=trial, rtol=tol)
            if "end_K" in trial:
                try:
                    row["steps"] = integrate(trial["end_K"], tol)
                except FAILURES as exc:
                    row["unresolved"] = str(exc)
            print(json.dumps(row, allow_nan=False), flush=True)
