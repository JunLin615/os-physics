"""Rebalance the returning shoe with continuous shear direction evolution."""
import json

import numpy as np

from .shoe_strip_balance import stroke


def compare(steps=4, level=1, divisions=2):
    if type(steps) is not int or steps < 1:
        raise ValueError("positive step count required")
    t = np.linspace(0., 1., steps+1)
    lift = .2e-6*np.r_[t, 1., t[-2::-1]]
    shift = -.2e-6*np.r_[np.zeros_like(t), 1., t[-2::-1]]
    old, new = [stroke(shift, divisions, level, lifts_m=lift, entry=True, ramp=mode)
                for mode in (False, True)]
    losses = [r["shear"]["loss_J"]+r["shear"]["opening_loss_J"] for r in new[1:]]
    return dict(steps=steps, level=level, divisions=divisions,
                pair_exceeded=any(r["pair_exceeded"] for r in old+new),
                withdrawal_J=sum(losses[:steps]), return_J=sum(losses[steps+1:]),
                change_N=np.subtract(new[-1]["force_N"], old[-1]["force_N"]).tolist(),
                peak_residual_N=max(r["residual_N"][-1] for r in old+new))


if __name__ == "__main__":
    for n, level in ((2, 0), (4, 0), (4, 1)):
        print(json.dumps(compare(n, level), allow_nan=False))
