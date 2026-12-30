"""Reconstruct shear over the common projected footprint of all saved states."""
import json

import numpy as np

from os_physics import overlap
from os_physics.contact_heat import _positive
from os_physics.surface_contact import _interior
from .shoe_strip_balance import stroke
from .shoe_strip_ramp import _point


def _regions(face, faces, shoe, platen):
    # Use a unit triangle in the shoe material chart. Each projected
    # platen triangle maps into this chart by one affine inverse per state.
    regions = [(np.eye(3)[:, 1:], [])]
    for a, b in zip(shoe, platen):
        source = a[face, 1:]
        inverse = np.linalg.inv(source[1:]-source[0])
        updated = []
        for ids in faces:
            target = b[ids, 1:]
            projected = (target-source[0]) @ inverse
            M = overlap._shape(target, np.linalg.inv(target[1:]-target[0]), source)
            for tri, history in regions:
                for _, part in overlap._clip(tri, projected):
                    updated.append((part, history+[(ids, M)]))
        regions = updated
    for tri, history in regions:
        yield np.column_stack([1-tri.sum(axis=1), tri]), history


def audit(rows, level=0):
    """Limit the missing-history contribution using its integrated normal force."""
    if (not rows or type(level) is not int or level < 0
            or any("shoe_xyz_m" not in r.get("partner", {}) or r["yz_m"] != rows[0]["yz_m"]
                   or r["local_faces"] != rows[0]["local_faces"]
                   or r["mu"] != rows[0]["mu"] for r in rows)):
        raise ValueError("one moving chart history and nonnegative level required")
    states = [r["partner"] for r in rows]
    shoe = np.array([r["shoe_xyz_m"] for r in states])
    platen = np.array([r["platen_xyz_m"] for r in states])
    kn, kt = states[0]["kn_Pa_m"], states[0]["kt_Pa_m"]
    if any(r["kn_Pa_m"] != kn or r["kt_Pa_m"] != kt for r in states):
        raise ValueError("constant contact law required")
    yz = np.asarray(rows[0]["yz_m"])
    faces = np.asarray(rows[0]["local_faces"])
    mu = rows[0]["mu"]
    if not 0. < mu < np.inf:
        raise ValueError("positive friction coefficient required")
    rule = _interior(level)
    count = 0
    known = active = 0.
    shear = np.zeros(2)
    for face in faces:
        area = .5*abs(np.linalg.det(yz[face[1:]]-yz[face[0]]))
        for tri, history in _regions(face, faces, shoe, platen):
            p = np.array([kn*(a[face, 0]-M @ b[ids, 0])
                          for a, b, (ids, M) in zip(shoe, platen, history)])
            t = np.array([-kt*(M @ yz[ids]-yz[face]) for ids, M in history])
            for part in _positive(tri @ p[-1]):
                patch = part @ tri
                weight = area*abs(np.linalg.det(patch))
                if not weight:
                    continue
                active += weight
                known += weight*np.mean(patch @ p[-1])
                for N in rule @ patch:
                    count += 1
                    stress = _point(p @ N, np.einsum("ijk,j->ik", t, N), mu, kt)[1]
                    shear += weight/len(rule)*stress
    clipped = states[-1]["clipped"]
    missing = clipped["compression_N"]-known
    if missing < -1e-10*clipped["compression_N"]:
        raise ArithmeticError("excess common pressure integral")
    return dict(level=level, samples=count, known_active_m2=float(active),
                missing_active_m2=float(max(0., clipped["active_m2"]-active)),
                known_compression_N=float(known), missing_cap_N=float(mu*max(0., missing)),
                known_shear_N=shear.tolist(), original_shear_N=rows[-1]["force_N"][1:],
                original_margin_N=rows[-1]["cap_margin_N"])


def crossing(resident_level=None, *, reentry=None, trace_steps=1):
    return stroke([0., 20e-6, 0.], entry=True, ramp=True, level=0,
                  force_fronts=[[-.001, .999, -1.001, -.001]], sample_normal=True,
                  platen=dict(E_Pa=7e9), rock_rad=[-2e-5, 2e-5, -2e-5],
                  lifts_m=[-.5e-6]*3, repartner=True, clip_partner=True, resident_level=resident_level,
                  reentry=reentry, trace_steps=trace_steps)


if __name__ == "__main__":
    rows = crossing()
    for end in (2, 3):
        for level in (0, 1, 2):
            print(json.dumps(dict(end=end, **audit(rows[:end], level)), allow_nan=False), flush=True)
