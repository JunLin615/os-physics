"""Compare two reentry laws at fixed motion, cancelling unaffected paths."""
import json

import numpy as np

from os_physics.contact_partner import crossings
from os_physics.contact_path_error import bound
from os_physics.contact_trace import trace
from os_physics.surface_contact import _interior
from .shoe_partner_full import _samples, crossing


def difference(yz, faces, platen, q, origin, kn, kt, mu, steps):
    # Reentry requires an earlier loaded edge exit, then a later loaded
    # entry. Any intervening open contact on the chart clears both springs.
    loaded = absent = affected = False
    for j in range(len(q)-1):
        for part in crossings(platen[j:j+2], faces, q[j:j+2], 1.):
            if part["face"] is None:
                absent = loaded
            elif not part["active"]:
                loaded = absent = False
            else:
                affected |= absent
                loaded, absent = True, False
    if not affected:
        return None
    args = yz, faces, platen, q
    radius = bound(*args, kn, kt, mu, steps=steps)["leg_work_J_m2"][-1]
    work = [trace(*args, origin, kn, kt, mu, reentry=name, steps=steps)["loss_J_m2"][-1]
            for name in ("reset", "carried")]
    return work[0]-work[1], 2*radius


def paired(rows, steps=1, *, level=None):
    if len(rows) < 2 or type(steps) is not int or steps < 1:
        raise ValueError("one or more legs and positive steps required")
    states = [r["partner"] for r in rows]
    yz = np.asarray(rows[-1]["yz_m"])
    faces = np.asarray(rows[-1]["local_faces"])
    shoe = np.asarray([s["shoe_xyz_m"] for s in states])
    platen = np.asarray([s["platen_xyz_m"] for s in states])
    kn, kt = states[-1]["kn_Pa_m"], states[-1]["kt_Pa_m"]
    if level is None:
        level = states[-1]["resident"]["level"]
    if type(level) is not int or level < 0:
        raise ValueError("nonnegative quadrature level required")
    centre = radius = area = 0.
    affected = count = 0
    for face, _, N, _, w, _, _ in _samples(yz, faces, shoe, platen, kn, _interior(level), True):
        count += 1
        d = difference(yz, faces, platen, N @ shoe[:, face], N @ yz[face], kn, kt, rows[-1]["mu"], steps)
        if d is not None:
            affected += 1
            centre += w*d[0]
            radius += w*d[1]
            area += w
    return dict(level=level, steps=steps, samples=count, affected=affected, affected_m2=float(area),
                reset_minus_carried_J=float(centre), radius_J=float(radius),
                interval_J=[float(centre-radius), float(centre+radius)])


if __name__ == "__main__":
    rows = crossing(0, reentry="carried")
    for n in (1, 2, 4):
        print(json.dumps(paired(rows, n), allow_nan=False), flush=True)
    print(json.dumps(paired(rows, 1, level=1), allow_nan=False), flush=True)
