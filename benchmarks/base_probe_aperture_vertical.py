"""Trace shared z translations through a brick interface at fixed y shift."""
from functools import partial
import json

import numpy as np

from .base_probe_aperture_clock import envelope
from .base_probe_aperture_path import mean
from .base_probe_aperture_position import bernstein, boxes
from .base_probe_aperture_root import localize
from .base_probe_cubic import aperture, assemble, tip
from .base_probe_gate_holdout import request
from .base_probe_ritz_integrals import analytic


def controls(measure, degree, segments, vertex, width):
    t = np.linspace(0., 1., degree+1)
    basis = bernstein(degree, t).T
    rows = []
    for left, right in segments:
        values = np.stack([measure((vertex[0]+12, vertex[1]+z), width)
                           for z in np.linspace(left, right, degree+1)])
        weights = np.linalg.solve(basis, values)
        rows.extend((weights, np.diff(weights, axis=0)*degree/(right-left)))
    return np.vstack(rows)


def study(space, resolution, divisions=2):
    data = request(False)
    probe = data["relative_probes"]["side"]
    if space == "Q3" and resolution in (1, 2):
        forms = assemble(resolution, 3)
        measure = partial(tip, resolution, 3, probe["axis"])
        segments = [z for _, z in boxes(12., resolution)]
        p = 3+int(len(segments) > 1)
    elif space == "Ritz" and resolution in (3, 4):
        p = resolution
        forms = tuple(np.asarray(a, float) for a in analytic(p)[:3])
        measure = partial(mean, p, probe["axis"])
        segments = [(-12., 12.)]
    else:
        raise ValueError("use Q3 n=1,2 or Ritz p=3,4")
    modes, = aperture(data, forms, partial(controls, measure, p, segments))
    return check(data, probe, modes, segments, p, divisions, space, resolution)


def check(data, probe, modes, segments, p, divisions, space, resolution):
    rows = envelope(*modes, data["times_s"], probe["readout"]["tau_s"],
                    probe["windows_s"][-1:], divisions=divisions)
    cells = []
    for rows_at_clock in rows:
        blocks = rows_at_clock.T.reshape(len(segments), 2*p+1, 4)
        pieces = [dict(interval_mm=segment, **localize(block[:p+1], block[p+1:], *segment))
                  for segment, block in zip(segments, blocks, strict=True)]
        cells.append(pieces)
    return dict(space=space, resolution=resolution, common_y_mm=12., cells=cells)


if __name__ == "__main__":
    for name, k in (("Q3", 1), ("Q3", 2), ("Ritz", 3), ("Ritz", 4)):
        print(json.dumps(study(name, k), allow_nan=False), flush=True)
