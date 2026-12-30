"""Compare original and translated rocking paths at the same pairing limit."""
import json
import math

import numpy as np

from os_physics.contact_front import pair_exposure, shift_interval
from .shoe_strip_balance import stroke
from .shoe_strip_pulse import pulse


def compare(shift_m=0., divisions=1, level=1, bins=4):
    if not math.isfinite(shift_m):
        raise ValueError("finite y bias required")
    rows = stroke(shift_m+np.array([0., -.04e-6, .12e-6]), divisions, level,
                  entry=True, ramp=True, rock_rad=[-2e-5, 2e-5, -2e-5])
    offsets = np.array([r["offset_m"] for r in rows])
    limit = rows[0]["pair_limit_m"]
    audit = shift_interval(offsets, limit, [1., 0.])
    exposed = [pair_exposure(r["yz_m"], r["local_faces"], r["signed_Pa"],
                             offsets[:i+1], limit, 128) for i, r in enumerate(rows)]
    heat, _, ref = pulse(rows, bins, level)
    return dict(shift_m=shift_m, divisions=divisions, level=level, bins=bins,
                frozen=audit, exposure=exposed, final_N=rows[-1]["force_N"],
                return_J=float(heat.sum()), preparation_J=rows[0]["shear"]["loss_J"],
                split_defect_J=float(abs(heat.sum(axis=0)-ref).sum()),
                peak_residual_N=max(r["residual_N"][-1] for r in rows))


if __name__ == "__main__":
    for n in (1, 2):
        for shift in (0., .16e-6):
            print(json.dumps(compare(shift, n), allow_nan=False))
