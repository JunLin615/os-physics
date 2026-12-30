"""Rebalance contact with shear integrated on the common endpoint footprint."""
import json

import numpy as np

from os_physics.contact_heat import _positive
from os_physics.surface_contact import _interior
from .shoe_partner_history import _regions, crossing
from .shoe_strip_traction import Traction


def loads(states, yz, faces, kn, kt, mu, level, compression):
    shoe = np.array([r["shoe_xyz_m"] for r in states])
    platen = np.array([r["platen_xyz_m"] for r in states])
    rule = _interior(level)
    shoe_rows, plate_rows, weights, pressures, trials = [], [], [], [], []
    for face in faces:
        area = .5*abs(np.linalg.det(yz[face[1:]]-yz[face[0]]))
        for tri, history in _regions(face, faces, shoe, platen):
            p = np.array([kn*(a[face, 0]-M @ b[ids, 0])
                          for a, b, (ids, M) in zip(shoe, platen, history)])
            t = np.array([-kt*(M @ yz[ids]-yz[face]) for ids, M in history])
            ids, M = history[-1]
            for part in _positive(tri @ p[-1]):
                patch = part @ tri
                weight = area*abs(np.linalg.det(patch))/len(rule)
                if not weight:
                    continue
                N = rule @ patch
                shoe_rows.append(N @ np.eye(len(yz))[face])
                plate_rows.append((N @ M) @ np.eye(len(yz))[ids])
                weights.extend([weight]*len(rule))
                pressures.append(p @ N.T)
                trials.append(N @ t)
    if not weights:
        return np.zeros((len(yz), 2)), np.zeros((len(yz), 2)), 0, mu*compression
    # Replay states in shoe material coordinates on the newly generated rule.
    law = Traction.from_samples(np.vstack(shoe_rows), np.array(weights), mu, kt)
    partner = dict(shape=np.vstack(plate_rows))
    for p, t in zip(np.hstack(pressures), np.concatenate(trials, axis=1)):
        normal, shear = law.sample(p, t, commit=True, partner=partner)
    missing = compression-normal.sum()
    if missing < -1e-10*compression:
        raise ArithmeticError("excess pressure on common footprint")
    return (np.array(shear["nodal_N"]), partner["reaction_N"][:, 1:],
            len(weights), float(mu*max(0., missing)))


def compare(level=0):
    rows = crossing(resident_level=level)
    return [dict(force_N=r["force_N"], margin_N=r["cap_margin_N"], residual_N=r["residual_N"][-1],
                 force_defect_N=float(np.linalg.norm(np.add(r["force_N"],
                     np.sum(r["partner"]["reaction_N"], axis=0)))), **r["partner"]["resident"])
            for r in rows]


if __name__ == "__main__":
    for k in (0, 1):
        print(json.dumps(compare(k), allow_nan=False), flush=True)
