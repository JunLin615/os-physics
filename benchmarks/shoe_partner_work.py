"""Resolve the last leg's distributed loss, including points no longer loaded."""
import json

import numpy as np

from os_physics.contact_trace import trace
from os_physics.surface_contact import _interior
from .shoe_partner_full import _samples, crossing


def sources(rows, share=.5, *, level=None, steps=None, bins=None, projected=False):
    """Reconstruct one leg on the final rule extended to all shoe material."""
    if len(rows) < 2 or not 0. <= share <= 1.:
        raise ValueError("need a leg and shoe heat share in [0,1]")
    states = [r["partner"] for r in rows]
    settings = states[-1]["resident"]
    reentry = settings.get("reentry")
    level = settings["level"] if level is None else level
    steps = settings["steps"] if steps is None and reentry else steps
    if (reentry not in ("reset", "carried") or type(level) is not int or level < 0
            or any(s["resident"].get("reentry") != reentry for s in states[1:])
            or any(any(s[key] != states[-1][key] for key in ("kn_Pa_m", "kt_Pa_m")) for s in states)
            or any(any(r[key] != rows[-1][key] for key in ("mu", "yz_m", "local_faces")) for r in rows)):
        raise ValueError("need a fixed material chart, law and reentry rule")
    yz = np.asarray(rows[-1]["yz_m"])
    faces = np.asarray(rows[-1]["local_faces"])
    shoe = np.asarray([s["shoe_xyz_m"] for s in states])
    platen = np.asarray([s["platen_xyz_m"] for s in states])
    kn, kt = states[-1]["kn_Pa_m"], states[-1]["kt_Pa_m"]
    left, right = np.zeros(len(yz)), np.zeros(len(yz))
    if bins is not None:
        if type(bins) is not int or bins < 1:
            raise ValueError("positive bin count required")
        L = np.zeros((bins, len(yz)))
        R = np.zeros_like(L)
        moving = np.zeros_like(L)
        radius = np.zeros_like(L)
    force = np.zeros(2)
    loss = dict(active=0., open=0., outside=0.)
    storage = dict(exit=0., entry=0.)
    area = slip = unresolved = 0.
    count = active_count = 0
    for face, ids, N, _, w, p, active in _samples(yz, faces, shoe, platen, kn, _interior(level), True):
        r = trace(yz, faces, platen, N @ shoe[:, face], N @ yz[face], kn, kt, rows[-1]["mu"],
                  steps=steps, reentry=reentry, last_bins=bins, projected=projected)
        if bins is not None:
            released = w*np.asarray(r["last_platen_bins_J_m2"])
            L[:, face] += share*released.sum(axis=1)[:, None]*N
            R += (1-share)*released
            moving += (1-share)*w*np.asarray(r["moving_platen_bins_J_m2"])
            radius += (1-share)*w*np.asarray(r["moving_radius_J_m2"])
        count += 1
        area += w
        work = w*r["loss_J_m2"][-1]
        slip += w*r["slip_m"][-1]
        loss["active" if active else "outside" if ids is None else "open"] += work
        left[face] += share*work*N
        right += (1-share)*w*np.asarray(r["platen_weights_J_m2"][-1])
        if active:
            active_count += 1
            if r["shear_Pa"] is None:
                # The time partition and clipped triangles can disagree
                # near a grazing edge. Bound missing end force separately.
                unresolved += w*rows[-1]["mu"]*p
            else:
                force += w*np.asarray(r["shear_Pa"])
        for e in r["edges"]:
            if e["leg"] == len(rows)-2:
                storage[e["kind"]] += w*e["storage_J_m2"]
    ref = states[-1]["clipped"]["reference_m2"]
    if abs(area-ref) > 1e-10*ref:
        raise ArithmeticError("incomplete reference area")
    history = {} if bins is None else dict(
        shoe_bins_J=L.tolist(), platen_bins_J=R.tolist(), moving_platen_bins_J=moving.tolist(),
        moving_radius_J=radius.tolist())
    return dict(**history, unresolved_cap_N=unresolved, samples=count, active_samples=active_count, level=level, steps=steps,
                share=share, reentry=reentry, work_J=sum(loss.values()), by_end_J=loss,
                area_m2=area, mean_slip_m=slip/area, edge_storage_J=storage,
                shoe_J=left.tolist(), platen_J=right.tolist(),
                source_defect_J=sum(loss.values())-left.sum()-right.sum(),
                shear_difference_N=(force-rows[-1]["force_N"][1:]).tolist())


if __name__ == "__main__":
    for name in ("reset", "carried"):
        history = crossing(0, reentry=name)
        for i in (2, 3):
            print(json.dumps(sources(history[:i]), allow_nan=False), flush=True)
