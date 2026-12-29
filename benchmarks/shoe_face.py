"""Nonisothermal warm shoe, eight independent thermal degrees of freedom."""
import json

import numpy as np
from scipy.optimize import root

from os_physics import solve
from .shoe_folds import coupon, dense_coupon
from .shoe_tree import FAILURES


def equations(previous=None, bath_K=320., *, divisions=1):
    mechanics, P, volume, H = dense_coupon(nodal=True, divisions=divisions)
    capacity = 1e6*(P.T @ volume)

    start = np.zeros(len(capacity)) if previous is None else np.asarray(previous, float)
    initial_stress = mechanics(start)[0]

    def evaluate(rise, dt):
        stress, B, area = mechanics(rise)
        mid = 300+.5*(P @ (rise+start))
        stored = capacity*(rise-start) + P.T @ (volume*2e-5*mid*(stress-initial_stress))
        inward = B @ (bath_K-300-rise)
        return stored+dt*(H @ rise-inward), inward, area

    return evaluate


def study(dt_s=2.5):
    if not 0 < dt_s < np.inf:
        raise ValueError("need positive finite duration")
    evaluate = equations()
    rows = []
    for t in (0., 11., 18.):
        seed = np.tile([.05*t, t], 4)
        row = dict(seed_K=(300+seed).tolist())
        rows.append(row)
        try:
            result = root(lambda r: evaluate(r, dt_s)[0], seed, tol=1e-11)
            residual, inward, area = evaluate(result.x, dt_s)
            row.update(candidate_K=(300+result.x).tolist(), residual_J=residual.tolist(), area_m2=area,
                       inward_W=inward.tolist(), above_bath_K=float(max(0., max(result.x)-20)))
            if not result.success or not np.max(abs(residual)) < 1e-9:
                raise RuntimeError(result.message if not result.success else "residual exceeds 1e-9 J")
            row["end_K"] = row.pop("candidate_K")
            data = coupon()
            data.pop("isothermal_groups")
            data.update(fixed_K={}, times_s=[0.,dt_s])
            data["stop_feedback"]["first_trial_K"] = row["end_K"]
            fields = solve(data)
            row.update(production_K=fields["temperature_K"],
                       imbalance_J=fields["intervals"][0]["imbalance_J"])
        except FAILURES as exc:
            row["unresolved"] = str(exc)
    return dict(step_s=dt_s, trials=rows)


if __name__ == "__main__":
    for dt in (1.5, 2.5):
        print(json.dumps(study(dt), allow_nan=False))
