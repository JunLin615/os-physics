"""Oblique shear, crossed diagonals and rotated material coordinates."""
import json

import numpy as np

from os_physics.contact_history import remap


def compare(replace=False):
    xy = .01*np.array([[0, 0], [1, 0], [1, 1], [0, 1]])
    old = xy[[[0, 1, 2], [0, 2, 3]]]
    new = xy[[[1, 2, 3], [1, 3, 0]]]
    a = np.array([np.eye(2), [[0., 1.], [-1., 0.]]])
    b = np.array([[[.6, .8], [-.8, .6]], [[-1., 0.], [0., -1.]]])
    state = dict(shear_Pa=[[3e5, 4e5], [-4e5, 3e5]], slip_m=[0., 1e-6],
                 dissipated_J_m2=[0., .5])
    row = remap(old, new, a, b, ["pad"]*2, ["pad", "other" if replace else "pad"],
                state, 1e12)
    if "unresolved" not in row:
        # Return a subsequent oblique step to the 0.5 MPa disk in each local frame.
        def restart(axes, stress):
            trial = np.array(stress)+axes @ [2e5, -1e5]
            scale = np.maximum(1., np.linalg.norm(trial, axis=1)/5e5)
            return np.einsum("ni,nij->nj", trial/scale[:, None], axes)
        row["direct_Pa"] = restart(a, state["shear_Pa"])[row["source"]].tolist()
        row["restarted_Pa"] = restart(np.array(row["axes"]), row["state"]["shear_Pa"]).tolist()
    return row


if __name__ == "__main__":
    print(json.dumps([compare(), compare(True)], allow_nan=False))
