"""Return heat from all three interval types during release and recontact."""
import json

import numpy as np

from .shoe_strip_balance import stroke


def compare(steps=2, level=0, divisions=1, fraction=1.):
    if type(steps) is not int or steps < 1:
        raise ValueError("positive step count required")
    t = np.linspace(0., 1., steps+1)
    lift = .2e-6*np.r_[t, 1., t[-2::-1]]
    shift = -.2e-6*np.r_[np.zeros_like(t), 1., t[-2::-1]]
    times = [.001]+[.001/steps]*steps
    hot = stroke(shift, divisions, level, lifts_m=lift, entry=True, ramp=True,
                 durations_s=times*2, fraction=fraction)
    cold = stroke(shift, divisions, level, lifts_m=lift, entry=True, ramp=True)
    for rows in (hot, cold):
        if rows[steps]["shear"]["closed_m2"] or rows[steps+1]["shear"]["closed_m2"]:
            raise RuntimeError("incomplete withdrawal")
    return dict(steps=steps, level=level, divisions=divisions, fraction=fraction,
                pair_exceeded=any(r["pair_exceeded"] for r in hot+cold),
                withdrawal_J=sum(r["input_J"] for r in hot[1:steps+1]),
                opening_J=fraction*sum(r["shear"]["opening_loss_J"] for r in hot[1:]),
                return_J=sum(r["input_J"] for r in hot[steps+2:]),
                peak_rise_K=max(max(r["rise_K"]) for r in hot),
                end_change_N=np.subtract(hot[-1]["force_N"], cold[-1]["force_N"]).tolist(),
                peak_defect_J=max(abs(r["heat_defect_J"]) for r in hot),
                peak_residual_N=max(r["residual_N"][-1] for r in hot+cold))


if __name__ == "__main__":
    for n in (1, 2, 4):
        print(json.dumps(compare(n), allow_nan=False))
