"""Separate the normal derivative jump in a continuous Q3 end-face trace."""
from functools import partial
import json

from mpmath import mp
import numpy as np

from .base_probe_aperture_clock import envelope
from .base_probe_aperture_position import bernstein, boxes
from .base_probe_aperture_root import hull
from .base_probe_aperture_residues import weights as independent
from .base_probe_cubic import aperture, assemble, weights
from .base_probe_gate_holdout import request


def jump(axis, y):
    # Right derivative minus left derivative at z=50 mm. Each cubic
    # cell has node spacing 50/3 mm. First average over 4 mm in y.
    x = np.zeros(12)
    x[-1] = 1.
    difference = np.array([2., -9., 18., -22., 18., -9., 2.])/100
    return np.kron(axis, np.kron(x, np.kron(weights(2, 3, y, 4), difference)))


def kernel(z):
    """Four-mm mean minus point of (z−50)₊ at z in mm."""
    return max(0., 2-abs(z-50))**2/8


def parts(axis, segments, vertex, width):
    # Equispaced interpolation amplifies small endpoint errors. Form
    # the vertical rows by split Simpson integration with 60 digits.
    ctx = mp.clone()
    ctx.dps = 60
    t = np.linspace(0., 1., 5)
    inverse = ctx.inverse(ctx.matrix(bernstein(4, t).T.tolist()))
    vertical, coeff = [], []
    for a, b in segments:
        nodes = [ctx.mpf(vertex[1])+a+(b-a)*u for u in t]
        rows = ctx.matrix([list(independent(ctx, "Q3", z, width)) for z in nodes])
        vertical.extend((inverse*rows).tolist())
        coeff.extend(inverse*ctx.matrix([kernel(z) for z in nodes]))
    x = np.zeros(12)
    x[-1] = 1.
    y = weights(2, 3, vertex[0]+12, width)
    raw = np.kron(np.kron(axis, np.kron(x, y)), np.array(vertical, float))
    if width:
        contribution = np.outer(np.array(coeff, float), jump(axis, vertex[0]+12))
    else:
        contribution = np.zeros_like(raw)
    return np.vstack((raw, contribution, raw-contribution))


def study():
    data = request(False)
    probe = data["relative_probes"]["side"]
    segments = [z for _, z in boxes(12., 2)]
    modes, = aperture(data, assemble(2, 3), partial(parts, probe["axis"], segments))
    rows = envelope(*modes, data["times_s"], probe["readout"]["tau_s"],
                    probe["windows_s"][-1:], divisions=2)

    def bounds(lines):
        ranges = [hull(block) for block in lines]
        return [min(a for a, b in ranges), max(b for a, b in ranges)]

    grouped = np.moveaxis(rows, -1, 1).reshape(2, 3, len(segments), 5, 4)
    output = []
    for i, segment in enumerate(segments):
        record = dict(interval_mm=segment)
        for j, name in enumerate(("total", "kink", "remainder")):
            block = grouped[:, j, i]
            record[name] = dict(range_pm=bounds(block), left_pm=bounds(block[:, :1]),
                                right_pm=bounds(block[:, -1:]))
        output.append(record)
    return output


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
