"""Rebalance the final rocking leg at multiple mechanical step counts."""
import json
import math

import numpy as np

from os_physics.contact_front import shift_interval
from .shoe_strip_balance import stroke
from .shoe_strip_mobile import _basis, _bath
from .shoe_strip_product import _product
from .shoe_strip_pulse import pulse


def compare(steps=2, bins=8, level=0, shift_m=.16e-6, divisions=1):
    """Keep the same preparation and bin grid across mechanical schedules."""
    if (any(type(n) is not int or n < 1 for n in (steps, bins, divisions))
            or bins % steps or not math.isfinite(shift_m)):
        raise ValueError("finite shift and positive counts with bins divisible by steps required")
    y = np.r_[0., np.linspace(-.04e-6, .12e-6, steps+1)]
    angle = np.r_[-2e-5, np.linspace(2e-5, -2e-5, steps+1)]
    rows = stroke(y+shift_m, divisions, 1, entry=True, ramp=True, rock_rad=angle)
    audit = shift_interval([r["offset_m"] for r in rows], rows[0]["pair_limit_m"], [1., 0.])
    q = np.indices((17, 5)).reshape(2, -1).T*math.pi/.01
    yz, faces = np.array(rows[0]["yz_m"]), np.array(rows[0]["local_faces"])
    count = bins//steps
    energy = np.zeros((bins, len(q)))
    p = np.empty((bins+1, len(yz)))
    split = endpoint = 0.
    for j in range(steps):
        start = j*count
        p[start:start+count+1] = np.linspace(rows[j+1]["signed_Pa"], rows[j+2]["signed_Pa"],
                                             count+1)

        def sample(point, heat):
            energy[start:start+count] += np.outer(heat, _basis(q, point[None])[0])

        deposited, _, reference = pulse(rows[:j+3], count, level, sample=sample)
        split += abs(reference-deposited.sum(axis=0)).sum()
        shear = rows[j+2]["shear"]
        endpoint += shear["opening_loss_J"]+shear["loss_J"]

    def bath(values):
        return _bath(q, yz, faces, values, 16, .01)

    power = energy*(bins/.001/.01**2)
    powers = np.stack([power, np.broadcast_to(power.mean(axis=0), power.shape)], axis=-1)
    _, (binned, uniform) = _product(q, powers, p, bath, .001, 4)
    return dict(steps=steps, bins=bins, level=level, shift_m=shift_m, divisions=divisions,
                pair_exceeded=audit["exceeded"], peak_offset_m=audit["peak"]["value_m"],
                energy_J=float(energy[:, 0].sum()), equilibrium_rule_J=endpoint,
                split_defect_J=float(split), peak_residual_N=max(r["residual_N"][-1] for r in rows),
                final_N=rows[-1]["force_N"], binned=binned, uniform=uniform)


if __name__ == "__main__":
    for shift in (0., .16e-6):
        for n in (1, 2, 4):
            try:
                row = compare(n, shift_m=shift)
            except RuntimeError as exc:
                row = dict(steps=n, shift_m=shift, unresolved=str(exc))
            print(json.dumps(row, allow_nan=False))
