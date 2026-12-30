"""Exchange during withdrawal and reclosure on the tilted shoe."""
import json

import numpy as np

from .shoe_strip_balance import stroke


def compare(steps=1, order=4, level=0, shape=(1, 1, 1)):
    if type(steps) is not int or steps < 1:
        raise ValueError("positive step count required")
    t = np.linspace(0., 1., steps+1)
    lift = .2e-6*np.r_[t, 1., t[-2::-1]]
    shift = -.2e-6*np.r_[np.zeros_like(t), 1., t[-2::-1]]
    times = [.001]+[.001/steps]*steps
    rows = stroke(shift, shape=shape, level=level, lifts_m=lift, entry=True, ramp=True,
                  durations_s=times*2, exchange_order=order, tolerance_K=1e-16)
    if any(r["shear"]["closed_m2"] for r in rows[steps:steps+2]):
        raise RuntimeError("incomplete withdrawal")
    return dict(steps=steps, order=order, level=level, shape=shape,
                pair_exceeded=any(r["pair_exceeded"] for r in rows),
                withdrawal_bath_J=sum(r["bath_J"] for r in rows[1:steps+1]),
                open_bath_J=rows[steps+1]["bath_J"],
                return_bath_J=sum(r["bath_J"] for r in rows[steps+2:]),
                end_N=rows[-1]["force_N"],
                peak_defect_J=max(abs(r["heat_defect_J"]) for r in rows),
                peak_residual_N=max(r["residual_N"][-1] for r in rows))


if __name__ == "__main__":
    for n in (1, 2, 4):
        for k in (None, 2, 4):
            print(json.dumps(compare(n, k), allow_nan=False))
