"""Bound extrema over one shared tip location for all eighth-pulse gates."""
import argparse
import json
from math import hypot

import numpy as np

from .base_probe_arrival_plane import readout
from .base_probe_wave_drag import EDGES, POINT, SIZE, SPEED, modes
from .base_probe_wave_quadrature import tip_field


def box(field, order, lo, hi):
    # Evaluate each tensor polynomial at local corners, midpoints and centre.
    grids = [np.stack([readout(2//order, order, .1*x/width)
                       for x in np.linspace(a, b, 3)])
             for a, b, width in zip(lo, hi, SIZE[1:], strict=True)]
    sampled = np.einsum("gijk,aj,bk->abgi", field, *grids)
    peak = np.max(np.linalg.norm(sampled, axis=-1), axis=-1)
    change = np.array([[1., 0., 0.], [-.5, 2., -.5], [0., 0., 1.]])
    control = np.einsum("abgi,ja,kb->jkgi", sampled, change, change)
    upper = np.max(np.linalg.norm(control, axis=-1))
    lower = np.maximum(0., np.maximum(control.min(axis=(0, 1)), -control.max(axis=(0, 1))))
    floor = np.max(np.linalg.norm(lower, axis=-1))
    return (floor, upper, lo, hi), peak


def study(order=2, inertia=1, strain=1, y_mm=24., z_mm=4., tolerance_nm=.002, limit=1000):
    radius = np.array([y_mm, z_mm])*.001
    lo, hi = POINT[1:]-radius, POINT[1:]+radius
    distance = min(*lo, *np.subtract(SIZE[1:], hi))
    side = hypot(SIZE[0], distance)/SPEED[0]
    if not np.all(radius > 0) or distance <= 0 or side <= EDGES[-1]:
        raise ValueError("require a positive box wholly before the lateral front")
    if not 0 < tolerance_nm < np.inf or type(limit) is not int or limit < 1:
        raise ValueError("positive tolerance and integer budget required")
    reference, tail = modes()
    field = tip_field(order, inertia, strain)-reference[:, :, None, None]
    margin = np.linalg.norm(tail)
    best, worst = np.inf, -np.inf
    cells = []

    def add(a, b):
        nonlocal best, worst, minimum, maximum
        entry, values = box(field, order, a, b)
        cells.append(entry)
        if values.min() < best:
            best = values.min()
            minimum = a+(b-a)*np.array(np.unravel_index(values.argmin(), values.shape))/2
        if values.max() > worst:
            worst = values.max()
            maximum = a+(b-a)*np.array(np.unravel_index(values.argmax(), values.shape))/2

    minimum = maximum = None
    cuts = [np.unique([a, b, np.clip(width/2, a, b)]) if order == 1 else [a, b]
            for a, b, width in zip(lo, hi, SIZE[1:], strict=True)]
    for y, u in zip(cuts[0], cuts[0][1:]):
        for z, v in zip(cuts[1], cuts[1][1:]):
            add(np.array([y, z]), np.array([u, v]))
    for split in range(limit+1):
        lower = min(c[0] for c in cells)
        upper = max(c[1] for c in cells)
        done = bool(max(best-lower, upper-worst)+2*margin <= tolerance_nm*1e-9)
        if done or split == limit:
            break
        j = max(range(len(cells)), key=lambda i: max(best-cells[i][0], cells[i][1]-worst))
        _, _, a, b = cells.pop(j)
        mid = (a+b)/2
        for i in (0, 1):
            for k in (0, 1):
                mask = [i, k]
                add(np.where(mask, mid, a), np.where(mask, b, mid))
    return dict(order=order, inertia=inertia, strain=strain, half_width_mm=[y_mm, z_mm],
                first_side_s=side, splits=split, resolved=done, tolerance_nm=tolerance_nm,
                minimum_peak_m=[float(max(0., lower-margin)), float(best+margin)],
                maximum_peak_m=[float(worst-margin), float(upper+margin)],
                minimum_witness_yz_m=minimum.tolist(), maximum_witness_yz_m=maximum.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--y-mm", type=float, default=24.)
    parser.add_argument("--z-mm", type=float, default=4.)
    parser.add_argument("--tolerance-nm", type=float, default=.002)
    parser.add_argument("--limit", type=int, default=1000)
    args = parser.parse_args()
    for order in (1, 2):
        for i in (0, 1):
            for j in (0, 1):
                print(json.dumps(study(order, i, j, **vars(args)), allow_nan=False), flush=True)
