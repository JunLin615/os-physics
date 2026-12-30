"""Localize a gate-5 aperture zero along one common y translation."""
from functools import partial
import json

import numpy as np

from .base_probe_aperture_clock import envelope
from .base_probe_aperture_path import mean
from .base_probe_aperture_position import bernstein
from .base_probe_cubic import aperture, assemble, tip
from .base_probe_gate_holdout import request
from .base_probe_ritz_integrals import analytic


def line(measure, p, vertex, width):
    # At z = −12 mm both squares remain strictly in one cell over
    # y in [−12,+12] mm on n=1,2 meshes. The point also stays inside.
    t = np.linspace(0., 1., p+1)
    values = np.stack([measure((vertex[0]+24*x-12, vertex[1]-12), width) for x in t])
    weights = np.linalg.solve(bernstein(p, t).T, values)
    return np.vstack((weights, np.diff(weights, axis=0)*p/24))


def hull(coefficients):
    center, offset, rate, remainder = coefficients.T
    radius = abs(offset)+abs(rate)+remainder
    return [float(min(center-radius)), float(max(center+radius))]


def split(rows, fraction):
    """Bernstein coefficients to the left and right of an interior parameter."""
    triangle = [rows]
    while len(triangle[-1]) > 1:
        old = triangle[-1]
        triangle.append((1-fraction)*old[:-1]+fraction*old[1:])
    return (np.array([r[0] for r in triangle]),
            np.array([r[-1] for r in reversed(triangle)]))


def localize(values, slopes, left=-12., right=12., depth=12):
    """Hull of all unresolved y values. A strict slope and endpoint signs prove uniqueness."""
    at_left, at_right = hull(values[:1]), hull(values[-1:])
    derivative = hull(slopes)
    opposite = ((at_left[0] > 0 and at_right[1] < 0)
                or (at_left[1] < 0 and at_right[0] > 0))

    def visit(rows, a, b, level):
        low, high = hull(rows)
        if low > 0 or high < 0:
            return []
        if level == depth:
            return [[a, b]]
        mid = (a+b)/2
        first, second = split(rows, .5)
        return visit(first, a, mid, level+1)+visit(second, mid, b, level+1)

    boxes = visit(values, left, right, 0)
    root = None if not boxes else [boxes[0][0], boxes[-1][1]]
    restricted = None
    if root:
        # The derivative can reverse away from every possible root.
        # Restrict its independent controls to the entire surviving hull.
        a, b = root
        _, tail = split(slopes, (a-left)/(right-left))
        inside, _ = split(tail, (b-a)/(right-a))
        restricted = hull(inside)
    unique = bool(opposite and restricted and (restricted[0] > 0 or restricted[1] < 0))
    return dict(left_pm=at_left, right_pm=at_right, slope_pm_mm=derivative,
                root_slope_pm_mm=restricted, unique=unique, possible_mm=root)


def study(space, k, divisions=2):
    data = request(False)
    probe = data["relative_probes"]["side"]
    if space == "Q3" and k in (1, 2):
        p = 3
        forms = assemble(k, p)
        measure = partial(tip, k, p, probe["axis"])
    elif space == "Ritz" and k in (3, 4):
        p = k
        forms = tuple(np.asarray(a, float) for a in analytic(k)[:3])
        measure = partial(mean, p, probe["axis"])
    else:
        raise ValueError("use Q3 n=1,2 or Ritz p=3,4")
    modes, = aperture(data, forms, partial(line, measure, p))
    rows = envelope(*modes, data["times_s"], probe["readout"]["tau_s"],
                    probe["windows_s"][-1:], divisions=divisions)
    cells = [localize(block.T[:p+1], block.T[p+1:]) for block in rows]
    return dict(space=space, resolution=k, common_z_mm=-12., cells=cells)


if __name__ == "__main__":
    for name, k in (("Q3", 1), ("Q3", 2), ("Ritz", 3), ("Ritz", 4)):
        print(json.dumps(study(name, k), allow_nan=False), flush=True)
