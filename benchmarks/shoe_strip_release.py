"""Add affine unloading only where the previously closed strip opens."""
import json

import numpy as np

from os_physics.contact_front import integrate
from .shoe_strip_balance import stroke


def compare(steps=1, level=1, divisions=2):
    if type(steps) is not int or steps < 1:
        raise ValueError("positive withdrawal count required")
    rows = stroke(np.zeros(steps+1), divisions, level, lifts_m=np.linspace(0., .2e-6, steps+1))
    history = []
    area = opening = endpoint = 0.
    for row in rows:
        if history:
            result = integrate(row["yz_m"], row["local_faces"], row["signed_Pa"],
                               row["trial_Pa"], row["mu"], 1e12, level,
                               history=history, release=True)
            opening += result["opening_loss_J"]
            endpoint += result["loss_J"]
            area += result["opened_m2"]
        history.append((row["signed_Pa"], row["trial_Pa"]))
    return dict(steps=steps, level=level, divisions=divisions,
                pair_exceeded=any(r["pair_exceeded"] for r in rows),
                initial_J=rows[0]["shear"]["stored_J"], endpoint_J=endpoint,
                opening_J=opening, combined_J=opening+endpoint,
                opened_m2=area, initial_m2=rows[0]["shear"]["closed_m2"])


if __name__ == "__main__":
    for steps in (1, 2, 4, 8):
        print(json.dumps(compare(steps), allow_nan=False))
