"""Common transverse registration and shared shutter errors on two narrow gates."""
from functools import partial
import json
from math import comb

import numpy as np

from .base_probe_aperture_clock import compare, envelope
from .base_probe_aperture_path import mean
from .base_probe_cubic import aperture, assemble, tip
from .base_probe_gate_holdout import request
from .base_probe_ritz_integrals import analytic


def bernstein(p, t):
    return np.array([comb(p, i)*t**i*(1-t)**(p-i) for i in range(p+1)])


def controls(measure, degree, radius, vertex, width):
    """Tensor Bernstein coefficients of one translated point or square row."""
    if not 0 <= radius <= 2:
        raise ValueError("registration radius must be 0 through 2 mm")
    # Q3 n=1,2 and global polynomials. The lower z edge nearest 50 mm
    # starts at 52 mm, so no point or edge passes a knot within this box.
    t = np.linspace(0., 1., degree+1)
    offsets = radius*(2*t-1)
    values = np.stack([measure((vertex[0]+y, vertex[1]+z), width)
                       for y in offsets for z in offsets])
    basis = bernstein(degree, t).T
    return np.linalg.solve(np.kron(basis, basis), values)


def study(space, resolution, radius_mm=1., divisions=8):
    data = request(False)
    probe = data["relative_probes"]["side"]
    axis = probe["axis"]
    if space == "Q3" and resolution in (1, 2):
        p = 3
        forms = assemble(resolution, p)
        measure = partial(tip, resolution, p, axis)
    elif space == "Ritz" and resolution in (3, 4):
        p = resolution
        forms = tuple(np.asarray(a, float) for a in analytic(p)[:3])
        measure = partial(mean, p, axis)
    else:
        raise ValueError("use Q3 n=1,2 or Ritz p=3,4")
    modes, = aperture(data, forms, partial(controls, measure, p, radius_mm))
    lines = envelope(*modes, data["times_s"], probe["readout"]["tau_s"],
                     probe["windows_s"][-2:], divisions=divisions)
    # Each control retains the same offset and rate for both gates.
    # Any translation uses the same convex weights on the controls.
    blocks = np.moveaxis(lines, -1, 0).reshape(-1, divisions, 2, 4)
    ranges = np.array([[c["gates_pm"]+[c["shared_pm"]]
                        for c in map(compare, block)] for block in blocks])

    def hull(array):
        return np.column_stack((array[..., 0].min(axis=(0, 1)),
                                array[..., 1].max(axis=(0, 1)))).tolist()

    corners = [hull(ranges[[i]]) for i in (0, p, p*(p+1), -1)]
    return dict(space=space, resolution=resolution, radius_mm=radius_mm,
                offset_divisions=divisions, ranges_pm=hull(ranges), corners_pm=corners)


if __name__ == "__main__":
    for name, k in (("Q3", 1), ("Q3", 2), ("Ritz", 3), ("Ritz", 4)):
        print(json.dumps(study(name, k), allow_nan=False), flush=True)
