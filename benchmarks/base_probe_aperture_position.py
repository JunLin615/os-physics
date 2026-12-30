"""Common transverse registration and shared shutter errors on two narrow gates."""
from functools import partial
import argparse
import json
from math import comb

import numpy as np

from .base_probe_aperture_clock import compare, envelope
from .base_probe_aperture_path import mean
from .base_probe_cubic import aperture, assemble, tip
from .base_probe_gate_holdout import request
from .base_probe_ritz_integrals import analytic
from .base_probe_witness import CASES


def bernstein(p, t):
    return np.array([comb(p, i)*t**i*(1-t)**(p-i) for i in range(p+1)])


def controls(measure, degree, radius, vertex, width):
    """Tensor Bernstein coefficients of one translated point or square row."""
    if not 0 <= radius <= 2:
        raise ValueError("registration radius must be 0 through 2 mm")
    # Q3 n=1,2 and global polynomials. The lower z edge nearest 50 mm
    # starts at 52 mm, so no point or edge passes a knot within this box.
    return rectangle(measure, degree, ((-radius, radius),)*2, vertex, width)


def rectangle(measure, degree, bounds, vertex, width):
    t = np.linspace(0., 1., degree+1)
    y_range, z_range = [np.linspace(a, b, degree+1) for a, b in bounds]
    values = np.stack([measure((vertex[0]+y, vertex[1]+z), width)
                       for y in y_range for z in z_range])
    basis = bernstein(degree, t).T
    return np.linalg.solve(np.kron(basis, basis), values)


def boxes(radius, n):
    """Split both center paths and all four edges at nodal element boundaries."""
    if not 0 <= radius <= 21:
        raise ValueError("registration radius must be 0 through 21 mm")
    paths = []
    for axis in range(2):
        cuts = {-radius, radius}
        for key in ("A", "B"):
            center = CASES[key][1][axis]
            for i in range(1, n):
                for offset in (-2, 0, 2):
                    split = 100*i/n-center-offset
                    if abs(split) < radius:
                        cuts.add(split)
        points = sorted(cuts)
        paths.append(list(zip(points, points[1:])) or [(0., 0.)])
    return [(y, z) for y in paths[0] for z in paths[1]]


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
    regions = boxes(radius_mm, resolution if space == "Q3" else 1)
    # If an edge traverses a knot, an integral can contain a variable
    # endpoint of a degree-p polynomial and hence a term of degree p+1.
    degree = p+int(len(regions) > 1)

    def coefficients(vertex, width):
        return np.vstack([rectangle(measure, degree, box, vertex, width) for box in regions])

    modes, = aperture(data, forms, coefficients)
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

    # The box list is lexicographic, and a box stores z fastest.
    stride = (degree+1)**2
    first = len({box[1] for box in regions})
    indices = [0, (first-1)*stride+degree, (len(regions)-first)*stride+stride-degree-1, -1]
    corners = [hull(ranges[[i]]) for i in indices]
    pieces = [dict(bounds_mm=box, ranges_pm=hull(ranges[i*stride:(i+1)*stride]))
              for i, box in enumerate(regions)]
    return dict(space=space, resolution=resolution, radius_mm=radius_mm,
                offset_divisions=divisions, pieces=pieces, ranges_pm=hull(ranges), corners_pm=corners)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radius-mm", type=float, default=1.)
    args = parser.parse_args()
    for name, k in (("Q3", 1), ("Q3", 2), ("Ritz", 3), ("Ritz", 4)):
        print(json.dumps(study(name, k, args.radius_mm), allow_nan=False), flush=True)
