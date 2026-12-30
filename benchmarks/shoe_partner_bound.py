"""Material-chord bias at fixed spatial quadrature on the rocking return."""
import json

import numpy as np

from os_physics.contact_path_error import bound
from os_physics.surface_contact import _interior
from .shoe_partner_full import _samples, crossing


def estimate(rows, steps=1, normalized=True):
    states = [r["partner"] for r in rows]
    yz = np.asarray(rows[-1]["yz_m"])
    faces = np.asarray(rows[-1]["local_faces"])
    shoe = np.asarray([s["shoe_xyz_m"] for s in states])
    platen = np.asarray([s["platen_xyz_m"] for s in states])
    kn, kt = states[-1]["kn_Pa_m"], states[-1]["kt_Pa_m"]
    level = states[-1]["resident"]["level"]
    energy = shear = unresolved = 0.
    count = 0
    for face, _, N, _, w, _, active in _samples(yz, faces, shoe, platen, kn, _interior(level), True):
        try:
            r = bound(yz, faces, platen, N @ shoe[:, face], kn, kt, rows[-1]["mu"], steps=steps, normalized=normalized)
        except ArithmeticError:
            unresolved += w
            continue
        count += 1
        energy += w*r["leg_work_J_m2"][-1]
        if active:
            shear += w*r["end_shear_Pa"]
    return dict(normalized=normalized, steps=steps, samples=count, unresolved_m2=float(unresolved),
                resolved_work_radius_J=float(energy), resolved_shear_radius_N=float(shear))


if __name__ == "__main__":
    rows = crossing(0, reentry="carried")
    print(json.dumps(estimate(rows, normalized=False), allow_nan=False), flush=True)
    for n in (1, 2, 4, 8):
        print(json.dumps(estimate(rows, n), allow_nan=False), flush=True)
