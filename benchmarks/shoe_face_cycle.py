"""Follow three untied coupon states through repeated synthetic bath switches."""
import json

import numpy as np
from scipy.optimize import root

from os_physics import solve
from .shoe_face import equations, study
from .shoe_folds import coupon
from .shoe_tree import FAILURES


def follow(initial_K, baths_K=(290., 320., 290.), dt_s=.25, subdivisions=1):
    """Continue locally from the previous root. Retain failed steps."""
    if (type(subdivisions) is not int or subdivisions < 1 or not 0 < dt_s < np.inf
            or not baths_K or not all(0 < t < np.inf for t in baths_K)):
        raise ValueError("positive subdivisions, duration and bath temperatures required")
    start = np.asarray(initial_K, float)-300
    if start.shape != (8,) or not np.all(np.isfinite(start) & (start > -300)):
        raise ValueError("eight positive temperatures required")
    data = coupon()
    data.pop("isothermal_groups")
    dt = dt_s/subdivisions
    data.update(fixed_K={}, times_s=[0.,dt])
    rows = []
    for bath in baths_K:
        for _ in range(subdivisions):
            row = dict(time_s=(len(rows)+1)*dt, bath_K=bath, start_K=(300+start).tolist())
            rows.append(row)
            try:
                evaluate = equations(start, bath)
                solution = root(lambda r: evaluate(r, dt)[0], start, tol=1e-11)
                residual, inward, area = evaluate(solution.x, dt)
                error = float(max(abs(residual)))
                row.update(max_residual_J=error, candidate_K=(300+solution.x).tolist())
                if not solution.success or not error < 1e-9:
                    raise RuntimeError(solution.message if not solution.success else "residual too large")
                row.update(end_K=row.pop("candidate_K"), area_m2=area,
                           inward_J=float(inward.sum()*dt))
                data.update(initial_K=row["start_K"])
                data["stop_feedback"].update(first_trial_K=row["end_K"], bath_K=bath)
                fields = solve(data)
                interval = fields["intervals"][0]
                row.update(production_error_K=float(max(abs(np.subtract(
                    fields["temperature_K"], row["end_K"])))),
                    imbalance_J=interval["imbalance_J"],
                    production_area_m2=interval["stop_feedback"]["active_area_m2"])
                start = solution.x
            except FAILURES as exc:
                row["unresolved"] = str(exc)
                return rows
    return rows


if __name__ == "__main__":
    for trial in study()["trials"]:
        for n in (1, 2, 4):
            row = dict(initial=trial, subdivisions=n)
            if "end_K" in trial:
                row["steps"] = follow(trial["end_K"], subdivisions=n)
            print(json.dumps(row, allow_nan=False))
