"""A local fold with two separate unknown face temperatures in the P1 coupon."""
import json

import numpy as np
from scipy.optimize import brentq, root

from os_physics import solve
from .shoe_folds import coupon, dense_coupon
from .shoe_tree import FAILURES


def equations():
    mechanics, projection, volume = dense_coupon()

    def evaluate(rise, dt):
        stress, ds, force, df, area = mechanics(rise)
        mid = 300+.5*(projection @ rise)
        weight = projection.T*(volume*2e-5)
        stored = rise+weight @ (mid*stress)
        capacity = np.eye(2)+weight @ (mid[:,None]*ds+.5*stress[:,None]*projection)
        transfer = .05*(rise[1]-rise[0])
        flux = np.array([transfer, .01*force*(20-rise[1])-transfer])
        gradient = np.array([[-.05,.05],[.05,-.05-.01*force]])
        gradient[1] += .01*(20-rise[1])*df
        return stored-dt*flux, capacity-dt*gradient, force, area

    return evaluate


def study(offset_s=1e-5):
    evaluate = equations()

    def turning(z):
        residual, tangent, _, _ = evaluate(z[:2], z[2])
        return [*residual, np.linalg.det(tangent)]

    result = root(turning, [.9,14.,1.4], tol=1e-11)
    if not result.success or max(abs(np.array(turning(result.x)))) > 1e-8:
        raise RuntimeError("fold solve unresolved")
    left, right, step = result.x
    dt = step+offset_s
    if not 0 < dt < np.inf:
        raise ValueError("need positive finite duration")
    data = dict(fold_K=[300+left,300+right], fold_s=step, step_s=dt,
                detached_K=[300.,300.], brackets=[])

    def left_at(t):
        return brentq(lambda l: evaluate(np.array([l,t]), dt)[0][0], 0., t, xtol=1e-13)

    def residual(t):
        return evaluate(np.array([left_at(t),t]), dt)[0][1]

    for a,b in ((11.,right),(right,17.)):
        row = dict(bounds_K=[300+a,300+b])
        data["brackets"].append(row)
        try:
            if min(abs(residual(a)), abs(residual(b))) < 1e-9:
                raise ArithmeticError("endpoint within tolerance, multiplicity unresolved")
            if residual(a)*residual(b) > 0:
                raise ArithmeticError("no sign change")
            t = brentq(residual, a, b, xtol=1e-12)
            rise = np.array([left_at(t),t])
            errors, tangent, force, area = evaluate(rise,dt)
            row.update(end_K=(300+rise).tolist(), residual_J=errors.tolist(),
                       determinant=float(np.linalg.det(tangent)), force_N=force, area_m2=area)
            model = coupon()
            model.update(fixed_K={}, isothermal_groups=[[0,2,4,6],[1,3,5,7]], times_s=[0.,dt])
            model["stop_feedback"]["first_trial_K"] = row["end_K"]*4
            fields = solve(model)
            row.update(production_K=fields["temperature_K"][:2],
                       imbalance_J=fields["intervals"][0]["imbalance_J"])
        except FAILURES as exc:
            row["unresolved"] = str(exc)
    return data


if __name__ == "__main__":
    for shift in (-1e-5, 0., 1e-5):
        print(json.dumps(study(shift), allow_nan=False))
