"""Recompute closure after the offset excursion, including open anchor reset."""
import json
import math

import numpy as np

from os_physics.contact_front import pair_exposure
from .shoe_strip_balance import stroke


def compare(excursion_m=.2e-6, steps=2, divisions=2, level=2, directions=128, dry_return=False,
            entry=False):
    """Release in x, shift -y while open, return y either open or during closure."""
    if type(steps) is not int or steps < 1 or not math.isfinite(excursion_m):
        raise ValueError("positive steps per leg and finite excursion required")
    t = np.linspace(0., 1., steps+1)
    lift = .2e-6*np.r_[t, 1., 1., t[-2::-1]]
    shift = -excursion_m*np.r_[np.zeros_like(t), 1., 0. if dry_return else 1.,
                               np.zeros(steps) if dry_return else t[-2::-1]]
    rows = stroke(shift, divisions, level, lifts_m=lift, entry=entry)
    if any(r["shear"]["closed_m2"] for r in rows[steps:steps+3]):
        raise RuntimeError("withdrawal failed to open all points")
    final = rows[-1]
    exposure = pair_exposure(final["yz_m"], final["local_faces"], final["signed_Pa"],
                             [r["offset_m"] for r in rows], final["pair_limit_m"], directions)
    return dict(excursion_m=excursion_m, steps=steps, divisions=divisions, level=level,
                directions=directions, dry_return=dry_return, exposure=exposure, entry=entry,
                final_N=final["force_N"], initial_N=rows[0]["force_N"],
                withdrawal_J=sum(r["shear"]["loss_J"] for r in rows[1:steps+1]),
                return_J=sum(r["shear"]["loss_J"] for r in rows[steps+3:]),
                peak_residual_N=max(r["residual_N"][-1] for r in rows),
                min_margin_N=min(r["cap_margin_N"] for r in rows))


if __name__ == "__main__":
    for steps in (1, 2, 4):
        for dry in (True, False):
            print(json.dumps(compare(steps=steps, dry_return=dry), allow_nan=False))
