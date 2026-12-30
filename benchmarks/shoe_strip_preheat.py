"""Attribute the final rocking exposure to all three thermal stages."""
import json
import math

import numpy as np

from os_physics.surface_contact import _interior
from .shoe_strip_balance import stroke
from .shoe_strip_mobile import _basis, _bath
from .shoe_strip_product import _product
from .shoe_strip_ramp import _pieces, _point


def compare(bins=4, level=0, shift_m=.16e-6):
    """One ms per stage with uniform heating during preparation."""
    if (type(bins) is not int or bins < 1 or type(level) is not int or level < 0
            or not math.isfinite(shift_m)):
        raise ValueError("positive bins, nonnegative level and finite shift required")
    rows = stroke(shift_m+np.array([0., -.04e-6, .12e-6]), 1, 1,
                  entry=True, ramp=True, rock_rad=[-2e-5, 2e-5, -2e-5])
    q = np.indices((17, 5)).reshape(2, -1).T*math.pi/.01
    yz, faces = np.array(rows[0]["yz_m"]), np.array(rows[0]["local_faces"])
    rule = _interior(level)

    def split(name):
        a, b, c = [np.array(r[name]) for r in rows]
        return np.concatenate([np.linspace(a, b, bins+1), np.linspace(b, c, bins+1)[1:]])

    p, trial = split("signed_Pa"), split("trial_Pa")
    energy = np.zeros((3*bins, len(q), 4))
    for face in faces:
        area = abs(np.linalg.det(yz[face[1:]]-yz[face[0]]))/2
        for tri in _pieces(p[::bins, face]):
            weight = area*abs(np.linalg.det(tri))/len(rule)
            for N in rule @ tri:
                local = p[:, face] @ N
                if local.max() <= 0. or not weight:
                    continue
                basis = _basis(q, (N @ yz[face])[None])[0]
                shear = np.einsum("ijk,j->ik", trial[:, face], N)
                cap = .2*max(0., local[0])
                prep = cap*max(0., math.hypot(*shear[0])-cap)/1e12
                work = _point(local, shear, .2, 1e12)[0].sum(axis=1)
                energy[:bins, :, 0] += weight*prep*basis/bins
                energy[bins:2*bins, :, 1] += weight*np.outer(work[:bins], basis)
                energy[2*bins:, :, 2] += weight*np.outer(work[bins:], basis)
    energy[:, :, 3] = energy[:, :, :3].sum(axis=2)

    def bath(values):
        return _bath(q, yz, faces, values, 16, .01)

    pressure = np.concatenate([np.repeat(p[:1], bins, axis=0), p])
    _, results = _product(q, energy*(bins/.001/.01**2), pressure, bath, .001, 4,
                          duration_s=.003, start=2*bins)
    return dict(bins=bins, level=level, shift_m=shift_m,
                pair_exceeded=any(r["pair_exceeded"] for r in rows),
                stages={k: dict(r, input_J=float(load)) for k, r, load in
                        zip(("preparation", "outward", "return", "all"),
                            results, energy[:, 0].sum(axis=0))})


if __name__ == "__main__":
    for n, k in ((4, 0), (8, 0), (8, 1)):
        print(json.dumps(compare(n, k), allow_nan=False))
