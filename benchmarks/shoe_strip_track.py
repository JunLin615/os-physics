"""Deposit final rocking losses in the translating platen's material chart."""
import json

import numpy as np

from os_physics.contact_track import trace
from .shoe_strip_balance import stroke
from .shoe_strip_pulse import pulse


def deposit(rows, bins, level, nodes_m, faces):
    heat = np.zeros((bins, len(nodes_m)))
    frozen = np.zeros_like(heat)
    missing = np.zeros((bins, 2))
    crossings = 0

    def track(path, pressure, energy):
        nonlocal crossings
        p, q = pressure
        start = -p/(q-p) if p < 0 < q else 0.
        end = p/(p-q) if p > 0 > q else 1.
        dt = .001
        for j in np.flatnonzero(energy):
            a, b = max(start, j/bins), min(end, (j+1)/bins)
            if not a < b:
                raise ArithmeticError("heat without positive contact duration")
            duration = dt*(b-a)
            segment = path[0]+np.array([[a], [b]])*(path[1]-path[0])
            for side, (xy, loads) in enumerate(((segment, heat), ([path[0]]*2, frozen))):
                result = trace(nodes_m, faces, xy, [energy[j]/duration]*2, duration)
                loads[j] += result["nodal_J"]
                missing[j, side] += result["uncovered_J"]
                if not side:
                    hits = {r["face"] for r in result["segments"] if r["face"] is not None}
                    crossings += int(len(hits) > 1)

    loads, _, reference = pulse(rows, bins, level, track=track)
    imbalance = loads.sum(axis=1)[:, None]-np.column_stack((heat.sum(axis=1),
                                                          frozen.sum(axis=1)))-missing
    return dict(bins=bins, level=level, pair_exceeded=any(r["pair_exceeded"] for r in rows),
                moving_J=heat.tolist(), frozen_J=frozen.tolist(), uncovered_J=missing.tolist(),
                crossing_bins=crossings, peak_defect_J=float(np.max(abs(imbalance))),
                unsplit_J=float(reference.sum()), total_J=float(loads.sum()),
                change_L1_J=float(abs((heat-frozen).sum(axis=0)).sum()))


def compare(bins=4, level=0, seam_m=.0001513):
    rows = stroke([0., -.04e-6, .12e-6], 1, 1, entry=True, ramp=True,
                  rock_rad=[-2e-5, 2e-5, -2e-5])
    nodes = [[y, z] for y in (0., seam_m, .01) for z in (0., .01)]
    faces = [[0, 2, 3], [0, 3, 1], [2, 4, 5], [2, 5, 3]]
    return dict(nodes_m=nodes, faces=faces, **deposit(rows, bins, level, nodes, faces))


if __name__ == "__main__":
    for n in (1, 4, 16):
        print(json.dumps(compare(n), allow_nan=False))
