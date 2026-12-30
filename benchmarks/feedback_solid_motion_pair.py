"""Resolve both sides of a moving prism fold using all free heat equations."""
import argparse
import json

import numpy as np
from scipy.optimize import root

from .feedback_solid_modes import compliance, growth, model
from .feedback_solid_motion_turn import moving, setup, turn


def study(n=4, depth=2, order=3, rise=10., offset=.001):
    system = setup(n, depth, order)
    case, _, _, _, _, active, _, H, _, free = system
    fixed = turn(system, rise)
    fold = moving(system, fixed, order)
    slope = fold["power_projection_K_W"]
    curvature = fold["curvature_per_K"][-1]
    if not 0 < offset < fold["incident_W"] or not slope*curvature:
        raise ValueError("require small positive power offset and nonzero projections")
    power = float(fold["incident_W"]-np.sign(slope*curvature)*offset)
    length = np.sqrt(abs(2*slope*offset/curvature))
    G = np.linalg.solve(H, np.eye(len(H))[:, active])
    extend = np.linalg.solve(G[active].T, G.T).T
    motion = compliance(case["structure"], free)

    def fields(d):
        temperature = np.full(len(motion), 300.)
        temperature[free] += d
        return dict(n=n, depth=depth, order=order, incident_W=power,
                    temperature_K=temperature.tolist(), displacement_m=(motion @ d).tolist())

    pair = []
    result = dict(n=n, depth=depth, order=order, initial_rise_K=rise, offset_W=offset,
                  fixed_W=fixed["incident_W"], moving=fold, incident_W=power, pair=pair)
    for sign in (-1, 1):
        initial = extend @ (fold["rise_K"]+sign*length*np.array(fold["direction"]))
        row = dict(sign=sign)
        pair.append(row)
        try:
            _, _, _, heat, samples, _ = model(fields(initial))
            fit = root(lambda d: H @ d-heat(d), initial, tol=1e-10)
            error = float(abs(fit.fun).max())
            row.update(residual_W=error, calls=fit.nfev, ray_counts=sorted(set(samples)))
            if not fit.success or error > 1e-10:
                raise RuntimeError(fit.message)
            state = fields(fit.x)
            row.update(peak_K=float(300.+fit.x.max()), temperature_K=state["temperature_K"],
                       tangent=growth(state))
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            row.update(unresolved=str(exc))
    if not any("unresolved" in r for r in pair):
        difference = np.subtract(pair[0]["temperature_K"], pair[1]["temperature_K"])
        result.update(difference_K=float(abs(difference).max()))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--depth", type=int, default=2)
    parser.add_argument("--order", type=int, default=3)
    parser.add_argument("--rise", type=float, nargs="+", default=[10., 14.])
    parser.add_argument("--offset", type=float, default=.001)
    args = vars(parser.parse_args())
    for rise in args.pop("rise"):
        try:
            result = study(**args, rise=rise)
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            result = dict(**args, rise=rise, unresolved=str(exc))
        print(json.dumps(result, allow_nan=False), flush=True)
