"""Replay an equilibrated strip path on a common refinement of contact fronts."""
import json
import math

import numpy as np

from os_physics.contact_heat import _positive
from os_physics.shear_ramp import advance, _on_disk
from os_physics.surface_contact import _interior, _release
from .shoe_strip_balance import stroke


def _pieces(pressures):
    """Subdivide by all signed pressure zero sets without splitting constant zero."""
    pieces = [np.eye(3)]
    for values in pressures:
        updated = []
        for tri in pieces:
            local = tri @ values
            if local.min() < 0 < local.max():
                for sign in (1, -1):
                    updated.extend(cut @ tri for cut in _positive(sign*local))
            else:
                updated.append(tri)
        pieces = updated
    return pieces


def _point(p, trial, mu, k, *, states=None):
    def project(vector, cap):
        size = math.hypot(*vector)
        return np.asarray(_on_disk(vector/size, cap)) if size > cap else vector

    shear = project(trial[0], mu*max(0., p[0]))
    if states is not None:
        states.append(shear)
    endpoint = shear.copy()
    energy = np.zeros((len(p)-1, 3))
    for j, (a, b, change) in enumerate(zip(p, p[1:], np.diff(trial, axis=0))):
        if b <= 0:
            if a > 0:
                energy[j, 0] = _release(shear, change*(a/(a-b)), mu*a, k)[1]
            shear = np.zeros(2)
            endpoint = shear
        elif a <= 0:
            active = change*(b/(b-a))
            shear = project(active, mu*b)
            endpoint = shear
            energy[j, 1] = .5*mu*b*max(0., math.hypot(*active)-mu*b)/k
        else:
            endpoint = project(endpoint+change, mu*b)
            row = advance(shear, change, mu*a, mu*b, k)
            shear = np.asarray(row["shear_Pa"])
            energy[j, 2] = row["loss_J_m2"]
        if states is not None:
            states.append(shear)
    return energy, shear, endpoint


def compare(steps=2, level=0, divisions=2):
    if type(steps) is not int or steps < 1 or type(level) is not int or level < 0:
        raise ValueError("positive step count and nonnegative quadrature level required")
    t = np.linspace(0., 1., steps+1)
    lift = .2e-6*np.r_[t, 1., t[-2::-1]]
    shift = -.2e-6*np.r_[np.zeros_like(t), 1., t[-2::-1]]
    rows = stroke(shift, divisions, 2, lifts_m=lift, entry=True)
    pressure = np.array([r["signed_Pa"] for r in rows])
    trial = np.array([r["trial_Pa"] for r in rows])
    yz = np.array(rows[0]["yz_m"])
    rule = _interior(level)
    energy = np.zeros((len(t)*2-1, 3))
    final = np.zeros(2)
    control = np.zeros(2)
    count = 0
    total = 0.
    for face in np.array(rows[0]["local_faces"]):
        area = abs(np.linalg.det(yz[face[1:]]-yz[face[0]]))/2
        for piece in _pieces(pressure[:, face]):
            patch = area*abs(np.linalg.det(piece))
            total += patch
            if patch == 0.:
                continue
            for N in rule @ piece:
                p = pressure[:, face] @ N
                if p.max() <= 0:
                    continue
                loss, shear, endpoint = _point(p, np.einsum("ijk,j->ik", trial[:, face], N), .2, 1e12)
                energy += loss*(patch/len(rule))
                control += endpoint*(patch/len(rule))
                final += shear*(patch/len(rule))
                count += 1
    return dict(steps=steps, level=level, divisions=divisions, points=count, area_m2=float(total),
                pair_exceeded=any(r["pair_exceeded"] for r in rows),
                opening_J=float(energy[:, 0].sum()), entry_J=float(energy[:, 1].sum()),
                continuing_J=float(energy[:, 2].sum()), withdrawal_J=float(energy[:steps].sum()),
                return_J=float(energy[steps+1:].sum()), shear_N=final.tolist(),
                rule_change_N=(final-control).tolist(),
                quadrature_change_N=(control-rows[-1]["force_N"][1:]).tolist(),
                change_N=(final-rows[-1]["force_N"][1:]).tolist())


if __name__ == "__main__":
    for steps, level in ((1, 0), (2, 0), (4, 0), (4, 1)):
        print(json.dumps(compare(steps, level), allow_nan=False))
