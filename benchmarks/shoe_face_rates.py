"""Integrate the untied coupon in continuous time from each discrete initial root."""
import json

import numpy as np
from scipy.integrate import solve_ivp

from .shoe_face import study
from .shoe_folds import dense_coupon
from .shoe_tree import FAILURES


def heat_capacity(P, volume, scheme):
    """P1 sensible heat capacity in J/K from element centroid weights."""
    diagonal = np.diag(1e6*(P.T @ volume))
    if scheme == "lumped":
        return diagonal
    if scheme != "consistent":
        raise ValueError("expected lumped or consistent heat capacity")
    # Integral of Ni Nj equals V(1+delta_ij)/20 on each tetrahedron.
    return diagonal/5 + 8e5*(P.T @ (volume[:, None]*P))


def rates(divisions=1, *, scheme="lumped", tolerance_N=1e-10):
    mechanics, P, volume, H = dense_coupon(nodal=True, divisions=divisions, tolerance_N=tolerance_N)
    capacity = heat_capacity(P, volume, scheme)

    def evaluate(rise, bath):
        _, B, area, ds = mechanics(rise, nodal_tangent=True)
        # Reversible work uses absolute element temperature times stress rate.
        weights = volume*2e-5*(300+P @ rise)
        effective = capacity + P.T @ (weights[:, None]*ds)
        heat = B @ (bath-300-rise)
        rate = np.linalg.solve(effective, heat-H @ rise)
        return rate, heat.sum(), area

    return evaluate


def integrate(initial_K, rtol=1e-7, *, divisions=1, scheme="lumped", observe=None,
              tolerance_N=1e-10, max_step_s=np.inf):
    evaluate = rates(divisions, scheme=scheme, tolerance_N=tolerance_N)
    start = np.asarray(initial_K, float)-300
    if start.shape != ((divisions+1)**3,) or not np.all(np.isfinite(start) & (start > -300)):
        raise ValueError("one positive temperature required per node")
    if not 1e-12 <= rtol <= .01:
        raise ValueError("relative tolerance outside study range")
    y = np.r_[start, 0.]
    rows = []
    for bath in (290., 320., 290.):
        def rhs(t, state):
            rate, power, _ = evaluate(state[:-1], bath)
            return np.r_[rate, power]
        result = solve_ivp(rhs, (0., .25), y, method="DOP853", rtol=rtol, atol=rtol*.01,
                           dense_output=observe is not None, max_step=max_step_s)
        if not result.success:
            raise RuntimeError(result.message)
        if observe is not None:
            observe(result.sol)
        y = result.y[:, -1]
        area = evaluate(y[:-1], bath)[2]
        rows.append(dict(bath_K=bath, end_K=(300+y[:-1]).tolist(), evaluations=result.nfev,
                         area_m2=area, cumulative_inward_J=y[-1]))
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
