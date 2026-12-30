"""Find two admissible synthetic thermometer responses with opposite decisions."""
import argparse
from fractions import Fraction as F
import json
import math

import numpy as np

from os_physics.probe_step import solve
from .panel_layer_strip import _project
from .probe_lag_box import request


def pulse_gain(rate, tau, start=.09, end=.11):
    """Integrate the two-stage step analytically, including a repeated pole."""
    if not 0 < tau < math.inf or not np.all(np.isfinite(rate) & (rate > 0)):
        raise ValueError("positive finite rates and lag required")
    slow, fast = np.minimum(rate, 1/tau), np.maximum(rate, 1/tau)
    delta = fast-slow
    moment = 1/slow+1/fast

    def primitive(t):
        # Factor out exp(-slow*t) from the two transient terms.
        quotient = np.divide(-np.expm1(-delta*t), delta,
                             where=delta != 0, out=np.full_like(delta, t))
        return t+moment*np.expm1(-slow*t)+(slow/fast)*np.exp(-slow*t)*quotient

    if not 0 <= start < .1 < end < math.inf:
        raise ValueError("window must straddle switch-off")
    return (primitive(end)-primitive(start)-primitive(end-.1))/(end-start)


def value(depth, outer, tau, axial, transverse):
    """Direct integral of each pair of thermal and sensor exponentials."""
    def gain(lam):
        return pulse_gain(.1*lam, tau)

    total = radius = 0.
    for fraction, weight in ((1., 2*(1-outer)), (.5, 2*outer-1)):
        result = _project(depth, fraction*depth, axial, transverse, gain)
        total += weight*result["rise_K"]
        radius += abs(weight)*result["radius_K"]
    return total, radius


def study(limit=.4772665, outer=.75, denominator=64, axial=4096, transverse=256, levels=6):
    if not math.isfinite(limit) or not 0 <= outer <= 1 or denominator < 1:
        raise ValueError("check detector and limit")
    from .probe_lag_cover import request as calibration
    cover = solve(calibration(levels))
    # Only use slow endpoints whose full rectangle has an affine witness.
    available = {s for leaf in cover["leaves"] if leaf["state"] == "feasible"
                 for s in leaf["lag_scales"][1]}
    if not available:
        return dict(unresolved="no verified rectangle")
    # Preserve the input arithmetic of fit_windows before presentation as floats.
    fast = float(F(.003)-F(.001)/2)
    a, ra = value(1/denominator, outer, fast, axial, transverse)
    trials = []
    for scale in sorted({min(available), max(available)}):
        point = solve(request(fast=[1., 1.], slow=[scale, scale]))
        if not point["feasible_witness"]:
            raise ArithmeticError("failed point verification")
        slow = float((F(.003)+3*F(.001)/2)*F(scale))
        b, rb = value(1/denominator, outer, slow, axial, transverse)
        mean, radius = .75*a+.25*b, .75*ra+.25*rb
        sign = 1 if mean-radius > limit else -1 if mean+radius < limit else 0
        trials.append(dict(fast_s=fast, slow_s=slow, slow_scale=scale,
                           calibration=point["retained"][0]["uniform"],
                           rise_K=mean, radius_K=radius, sign=sign))
    return dict(limit_K=limit, outer_weight=outer, depth_m=.01/denominator, trials=trials,
                opposite={r["sign"] for r in trials} == {-1, 1})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels", type=int, default=6)
    parser.add_argument("--limit", type=float, default=.4772665)
    parser.add_argument("--outer", type=float, default=.75)
    parser.add_argument("--denominator", type=int, default=64)
    parser.add_argument("--axial", type=int, default=4096)
    parser.add_argument("--transverse", type=int, default=256)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
