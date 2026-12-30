"""Coulomb work along a prescribed piecewise affine moving P1 geometry."""
import json

import numpy as np

from os_physics.contact_partner import crossings, locate
from .shoe_partner_history import crossing
from .shoe_strip_ramp import _point


def stroke(yz, faces, x, q, original, kn, kt, steps):
    """Interpolate each stable partner/contact segment separately in time."""
    if type(steps) is not int or steps < 1 or not 0. < kn < np.inf or not 0. < kt < np.inf:
        raise ValueError("positive subdivisions and stiffnesses required")
    yz, x, q = np.asarray(yz), np.asarray(x), np.asarray(q)
    events = crossings(x, faces, q, 1.)
    if any(e["face"] is None for e in events):
        raise ValueError("cannot infer friction or release heat outside chart")
    times = [0.]
    for e in events:
        # Include an interior point even if both ends of a contact pulse
        # carry zero pressure.
        times.extend(np.linspace(e["start_s"], e["end_s"], 2*steps+1)[1:])
    pressures, trials = [], []
    zeros = {e["end_s"] for e, f in zip(events, events[1:]) if e["active"] != f["active"]}
    for t in times:
        plate = (1-t)*x[0]+t*x[1]
        point = (1-t)*q[0]+t*q[1]
        M = locate(yz, faces, plate[:, 1:], point[None, 1:])[0][0]
        pressures.append(0. if t in zeros else kn*(point[0]-M @ plate[:, 0]))
        trials.append(-kt*(M @ yz-original))
    return np.array(times), np.array(pressures), np.array(trials)


def audit(rows, steps=1):
    if (type(steps) is not int or steps < 1 or len(rows) < 2
            or any("shoe_xyz_m" not in r.get("partner", {}) or r["mu"] != rows[0]["mu"]
                   or r["local_faces"] != rows[0]["local_faces"] or r["yz_m"] != rows[0]["yz_m"]
                   for r in rows)):
        raise ValueError("positive subdivisions and one moving history required")
    states = [r["partner"] for r in rows]
    start = states[0]
    for r in states:
        if any(not np.array_equal(r[key], start[key]) for key in
               ("shoe_shape", "area_m2", "kn_Pa_m", "kt_Pa_m")):
            raise ValueError("keep the same shoe samples and contact law")
    yz = np.array(rows[0]["yz_m"])
    mu, kn, kt = rows[0]["mu"], start["kn_Pa_m"], start["kt_Pa_m"]
    if mu <= 0.:
        raise ValueError("positive friction required")
    x = np.array([r["platen_xyz_m"] for r in states])
    q = np.array(start["shoe_shape"]) @ np.array([r["shoe_xyz_m"] for r in states])
    p = np.array([r["signed_Pa"] for r in states])
    t = np.array([r["trial_Pa"] for r in states])
    work = np.zeros(len(states)-1)
    base = np.zeros_like(work)
    reaction = np.zeros(2)
    for i, (w, N) in enumerate(zip(start["area_m2"], start["shoe_shape"])):
        base += w*_point(p[:, i], t[:, i], mu, kt)[0].sum(axis=1)
        pressure, trial = [p[0, i]], [t[0, i]]
        cuts = []
        for j in range(len(work)):
            _, pp, tt = stroke(yz, rows[0]["local_faces"], x[j:j+2], q[j:j+2, i],
                               N @ yz, kn, kt, steps)
            # Keep the common saved values even where projection differs
            # by roundoff, so only interior samples change.
            pressure.extend(pp[1:-1])
            trial.extend(tt[1:-1])
            pressure.append(p[j+1, i])
            trial.append(t[j+1, i])
            cuts.append(len(pressure)-1)
        loss, shear, _ = _point(np.asarray(pressure), np.asarray(trial), mu, kt)
        work += w*np.add.reduceat(loss.sum(axis=1), [0]+cuts[:-1])
        reaction += w*shear
    normal = rows[-1]["partner"]["clipped"]["compression_N"]
    return dict(steps=steps, endpoint_J=base.tolist(), moving_J=work.tolist(),
                change_J=(work-base).tolist(), shear_N=reaction.tolist(),
                margin_N=float(mu*normal-np.linalg.norm(reaction)))


if __name__ == "__main__":
    data = crossing()
    for k in (1, 2, 4, 8):
        print(json.dumps(audit(data, k), allow_nan=False), flush=True)
