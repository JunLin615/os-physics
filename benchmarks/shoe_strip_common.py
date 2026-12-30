"""Common spatial rule for source and bath contrasts across rocking schedules."""
import json
import math

import numpy as np

from os_physics.surface_contact import _interior
from .shoe_strip_balance import stroke
from .shoe_strip_mobile import _basis, _bath
from .shoe_strip_product import _product
from .shoe_strip_ramp import _pieces, _point


def _interpolate(rows, bins):
    count = bins//(len(rows)-2)

    def field(name):
        v = np.array([r[name] for r in rows])
        return np.concatenate([v[:2]]+[np.linspace(a, b, count+1)[1:] for a, b in zip(v[1:], v[2:])])

    return field("signed_Pa"), field("trial_Pa")


def compare(coarse=1, fine=2, bins=8, level=0, shift_m=.16e-6):
    if (any(type(n) is not int or n < 1 for n in (coarse, fine, bins))
            or bins % coarse or bins % fine or type(level) is not int or level < 0
            or not math.isfinite(shift_m)):
        raise ValueError("check step counts, common bins, level and shift")

    def path(n):
        return stroke(np.r_[0., np.linspace(-.04e-6, .12e-6, n+1)]+shift_m, 1, 1,
                      rock_rad=np.r_[-2e-5, np.linspace(2e-5, -2e-5, n+1)], entry=True, ramp=True)

    rows = [path(n) for n in (coarse, fine)]
    yz = np.array(rows[0][0]["yz_m"])
    faces = np.array(rows[0][0]["local_faces"])
    fields = [_interpolate(r, bins) for r in rows]
    fronts = np.unique([r["signed_Pa"] for history in rows for r in history], axis=0)
    q = np.indices((17, 5)).reshape(2, -1).T*math.pi/.01
    energy = np.zeros((bins, len(q), 2))
    rule = _interior(level)
    points = 0
    for face in faces:
        area = abs(np.linalg.det(yz[face[1:]]-yz[face[0]]))/2
        for tri in _pieces(fronts[:, face]):
            weight = area*abs(np.linalg.det(tri))/len(rule)
            if not weight:
                continue
            for N in rule @ tri:
                if (fronts[:, face] @ N).max() <= 0:
                    continue
                points += 1
                basis = _basis(q, (N @ yz[face])[None])[0]
                for i, (p, trial) in enumerate(fields):
                    local = np.einsum("ijk,j->ik", trial[:, face], N)
                    work = _point(p[:, face] @ N, local, .2, 1e12)[0][-bins:]
                    energy[:, :, i] += weight*np.outer(work.sum(axis=1), basis)

    def bath(values):
        return _bath(q, yz, faces, values, 16, .01)

    power = energy*(bins/.001/.01**2)
    cases = [_product(q, power, p[1:], bath, .001, 4)[1] for p, _ in fields]
    contrast = {}
    for name in cases[0][0]:
        a, b, c, d = [item[name] for row in cases for item in row]
        contrast[name] = dict(source=b-a, bath=c-a, interaction=(d-c)-(b-a), total=d-a)
    return dict(coarse=coarse, fine=fine, bins=bins, shift_m=shift_m, level=level, points=points,
                pair_exceeded=any(r["pair_exceeded"] for history in rows for r in history),
                energy_J=energy[:, 0].sum(axis=0).tolist(), by_bath_source=cases,
                change=contrast)


if __name__ == "__main__":
    for n, m, k in ((1, 2, 0), (1, 2, 1), (2, 4, 0)):
        try:
            row = compare(n, m, level=k)
        except RuntimeError as exc:
            row = dict(coarse=n, fine=m, level=k, unresolved=str(exc))
        print(json.dumps(row, allow_nan=False))
