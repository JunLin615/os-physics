"""Audit hypothetical withdrawal offsets against the fixed first-stroke pressure."""
import json

import numpy as np

from os_physics.contact_front import pair_exposure
from .shoe_strip_balance import stroke


def compare(excursion_m, directions=32):
    row, = stroke([0.], divisions=2, level=2)
    yz = np.array(row["yz_m"])
    first = -np.array(row["trial_Pa"])/1e12
    # Fully withdrawn, no elastic deflection. Shift the platen along -y.
    withdrawn = np.column_stack((2e-6+1e-4*yz[:, 1]+excursion_m, -1e-4*yz[:, 0]))
    return dict(excursion_m=excursion_m, directions=directions,
                **pair_exposure(yz, row["local_faces"], row["signed_Pa"],
                                [withdrawn, first], row["pair_limit_m"], directions))


if __name__ == "__main__":
    for excursion in (0., .2e-6):
        for directions in (16, 64, 256):
            print(json.dumps(compare(excursion, directions), allow_nan=False))
