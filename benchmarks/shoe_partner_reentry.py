"""Bracket the influence of missing histories and trace an exiting material point."""
import json

import numpy as np

from os_physics.contact_partner import crossings, locate
from .shoe_partner_history import audit as common, crossing
from .shoe_partner_motion import audit as moving
from .shoe_strip_ramp import _point


def witness(rows, yz_m, steps=8):
    """One continuously loaded leg on each side of a single absence."""
    if len(rows) != 3 or type(steps) is not int or steps <= 0:
        raise ValueError("three saves and positive subdivision count required")
    yz = np.array(rows[0]["yz_m"])
    faces = rows[0]["local_faces"]
    N = locate(yz, faces, yz, [yz_m])[0][0]
    states = [r["partner"] for r in rows]
    kn, kt, mu = states[0]["kn_Pa_m"], states[0]["kt_Pa_m"], rows[0]["mu"]
    a = N @ np.array([r["shoe_xyz_m"] for r in states])
    b = np.array([r["platen_xyz_m"] for r in states])
    legs = []
    for j in range(2):
        pieces = crossings(b[j:j+2], faces, a[j:j+2], 1.)
        if (len(pieces) != 2 or not pieces[j]["active"] or pieces[1-j]["face"] is not None):
            raise ValueError("require one loaded exit and one loaded reentry")
        p, trial = [], []
        span = pieces[j]
        for t in np.linspace(span["start_s"], span["end_s"], steps+1):
            plate = (1-t)*b[j]+t*b[j+1]
            point = (1-t)*a[j]+t*a[j+1]
            M = locate(yz, faces, plate[:, 1:], point[None, 1:])[0][0]
            p.append(kn*(point[0]-M @ plate[:, 0]))
            trial.append(-kt*((M-N) @ yz))
        legs.append((span, np.asarray(p), np.asarray(trial)))
    out, p, trial = legs[0]
    _, shear, _ = _point(p, trial, mu, kt)
    entry, q, t = legs[1]
    cases = {}
    for name, seed in (("reset", np.zeros(2)), ("carried", shear)):
        states = []
        loss, final, _ = _point(q, (t-t[0])+seed, mu, kt, states=states)
        cases[name] = dict(initial_Pa=states[0].tolist(), end_Pa=final.tolist(),
                           return_work_J_m2=float(loss.sum()))
    return dict(yz_m=yz_m, steps=steps, exit_fraction=out["end_s"],
                reentry_fraction=entry["start_s"], exit_shear_Pa=shear.tolist(),
                exit_storage_J_m2=float(shear @ shear/(2*kt)), cases=cases)


def study(rows, steps=8, level=1):
    current = moving(rows, steps)
    known = common(rows, level)
    state = rows[-1]["partner"]
    mu = rows[-1]["mu"]
    sampled_cap = mu*float(np.asarray(state["area_m2"]) @ np.maximum(0., state["signed_Pa"]))
    integrated_cap = mu*state["clipped"]["compression_N"]
    shear = float(np.linalg.norm(current["shear_N"]))
    return dict(samples=len(state["area_m2"]), sampled_cap_N=sampled_cap,
                integrated_cap_N=integrated_cap, cap_overestimate_N=sampled_cap-integrated_cap,
                sampled_unused_N=sampled_cap-shear, actual_excess_N=shear-integrated_cap,
                missing_cap_N=known["missing_cap_N"],
                max_history_difference_N=2*known["missing_cap_N"],
                point=witness(rows, [1e-5, .005], steps))


if __name__ == "__main__":
    rows = crossing()
    for k in (2, 8):
        print(json.dumps(study(rows, k), allow_nan=False), flush=True)
