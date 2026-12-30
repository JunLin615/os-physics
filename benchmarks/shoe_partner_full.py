"""Integrate both partner forces after replay through moving chart edges."""
import json

import numpy as np

from os_physics.contact_heat import _positive
from os_physics.contact_trace import trace
from os_physics.surface_contact import _interior
from .shoe_partner_history import _regions, crossing
from .shoe_strip_ramp import _pieces


def _edge_cuts(face, faces, shoe, platen):
    # Split the reference shoe by all prior exterior edge lines. Interior
    # partner changes need no jump split because the chart is continuous.
    edges = {(int(i), int(j)) for f in faces for i, j in zip(f, np.roll(f, -1))}
    for a, b in zip(shoe, platen):
        for i, j in sorted(edges):
            if (j, i) not in edges:
                dy, dz = b[j, 1:]-b[i, 1:]
                yield (a[face, 1:]-b[i, 1:]) @ [-dz, dy]


def _samples(yz, faces, shoe, platen, kn, rule, include_open=False):
    """Extend the equilibrium rule to points that ended open or outside."""
    for face in faces:
        area = .5*abs(np.linalg.det(yz[face[1:]]-yz[face[0]]))
        cuts = list(_edge_cuts(face, faces, shoe[:-1], platen[:-1]))
        for tri, history in _regions(face, faces, shoe[-1:], platen[-1:]):
            ids, M = history[-1]
            base = platen[-1, ids[0], 0]
            p = kn*((shoe[-1, face, 0]-base)-M @ (platen[-1, ids, 0]-base))
            patches = [(part, True) for part in _positive(tri @ p)]
            if include_open:
                if (tri @ p).max() <= 0.:
                    patches.append((np.eye(3), False))
                else:
                    patches.extend((part, False) for part in _positive(-tri @ p))
            for part, active in patches:
                patch = part @ tri
                for sub in _pieces([patch @ c for c in cuts]):
                    block = sub @ patch
                    w = area*abs(np.linalg.det(block))/len(rule)
                    if w == 0.:
                        continue
                    for N in rule @ block:
                        yield face, ids, N, N @ M, w, N @ p, active
        if include_open:
            # Exterior edge lines partition coverage. Test each centroid
            # against all current platen triangles to handle concavity.
            triangles = platen[-1, faces, 1:]
            inv = np.linalg.inv(triangles[:, 1:]-triangles[:, :1])
            boundary = list(_edge_cuts(face, faces, shoe[-1:], platen[-1:]))
            for part in _pieces(boundary):
                centre = part.mean(axis=0) @ shoe[-1, face, 1:]
                uv = ((centre-triangles[:, :1]) @ inv)[:, 0]
                if np.any((uv >= 0.).all(axis=1) & (uv.sum(axis=1) <= 1.)):
                    continue
                for sub in _pieces([part @ c for c in cuts]):
                    block = sub @ part
                    w = area*abs(np.linalg.det(block))/len(rule)
                    if w:
                        for N in rule @ block:
                            yield face, None, N, None, w, 0., False


def loads(states, yz, faces, kn, kt, mu, level, compression, reentry, steps):
    shoe = np.asarray([s["shoe_xyz_m"] for s in states])
    platen = np.asarray([s["platen_xyz_m"] for s in states])
    rule = _interior(level)
    left = np.zeros_like(yz, dtype=float)
    right = np.zeros_like(left)
    count = entries = 0
    cap = used = 0.
    for face, ids, N, M, w, p, _ in _samples(yz, faces, shoe, platen, kn, rule):
        count += 1
        r = trace(yz, faces, platen, N @ shoe[:, face], N @ yz[face],
                  kn, kt, mu, steps=steps, reentry=reentry, work=False)
        if r["shear_Pa"] is None:
            raise ArithmeticError("current interior sample outside moving chart")
        force = w*np.asarray(r["shear_Pa"])
        left[face] += N[:, None]*force
        right[ids] -= M[:, None]*force
        used += w*mu*p
        if any(e["kind"] == "entry" for e in r["edges"]):
            entries += 1
            cap += w*mu*p
    if abs(used-mu*compression) > 1e-10*mu*compression:
        raise ArithmeticError("inconsistent pressure on replay partition")
    return left, right, count, dict(reentry=reentry, steps=steps, entries=entries, entry_cap_N=cap)


def compare(reentry, steps=1, level=0):
    rows = crossing(resident_level=level, reentry=reentry, trace_steps=steps)
    return [dict(force_N=r["force_N"], margin_N=r["cap_margin_N"], residual_N=r["residual_N"][-1],
                 force_defect_N=float(np.linalg.norm(np.add(r["force_N"],
                     np.sum(r["partner"]["reaction_N"], axis=0)))), **r["partner"]["resident"])
            for r in rows]


if __name__ == "__main__":
    for name in ("reset", "carried"):
        print(json.dumps(compare(name), allow_nan=False), flush=True)
