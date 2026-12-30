"""One clock and one capped density under two continuous placement errors."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np

from os_physics.base_probe_cap import _partition
from os_physics.base_probe_vector import _trial
from .base_probe_clock_box import prepare
from .base_probe_gap import upward
from .base_probe_local_fit import replay, solve
from .base_probe_placement_box import extent
from .base_probe_placement_joint import curvature
from .base_probe_wave_audit import norm_upper, overlay, rational, support


def project(grid, center, values, sample, cap, radius):
    """One fixed direction and centroid multiplier valid on the whole clock box."""
    areas, points, (weights,) = overlay([grid], center)
    field = (weights @ values[sample]).reshape(len(areas), 3, -1)
    template = _partition(8).mean(1)/8
    masses = [a/64 for a in areas for _ in template]
    scores = (template @ field.astype(float)).reshape(len(masses), -1, 3)
    centers = (template @ points.astype(float)).reshape(-1, 2)
    _, _, _, dual, tilt = _trial(scores, masses, Q(cap), 20, centers, radius)
    d = rational(dual)
    d /= max(Q(1), sum(map(norm_upper, d)))
    return values @ d.ravel(), rational(tilt)


def floors(grid, center, projection, tiles, margins, tail, cap, radius):
    areas, points, (weights,) = overlay([grid], center)
    field, tilt = projection
    base = points.reshape(-1, 2) @ tilt-radius*norm_upper(tilt)
    lower = [support(weights @ row+base, areas, cap) for row in field]
    return [min(lower[i] for i in ids)-margin-tail
            for ids, margin in zip(tiles, margins, strict=True)]


def feasible(grid, centers, field, tail, levels):
    areas, points, maps = overlay([grid]*len(centers), centers=centers)
    values = np.concatenate([m @ field for m in maps], axis=-1).reshape(len(areas), 3, -1)
    result = solve(np.array(areas, object), points, values, tail, levels)
    peak = replay(points, values, result["witness"], tail)
    if peak != result["history"][-1]["upper_nm"]:
        raise ArithmeticError("witness replay failed")
    return peak, result["witness"]


def study(n=26, y_um=1000, z_um=200, cells=8, rate_ppm=100, rate_cells=1,
          intervals=2, levels=3):
    if any(type(x) is not int or x <= 0 for x in (y_um, z_um, intervals, levels)):
        raise ValueError("positive integer radii in microns and subdivision counts")
    ry, rz = Q(y_um, 1000), Q(z_um, 1000)
    extent(0, ry)
    extent(1, rz)
    box = [(-24-ry, -4-rz), (24+ry, -4-rz), (24+ry, 4+rz), (-24-ry, 4+rz)]
    time = prepare([(n, 2, "")], cells, True, rate_ppm, rate_cells, True)
    grid, = time["grids"]
    values, = time["traces"]
    tail = time["tail"]
    cap, radius = 12, 10
    dy, dz = 2*ry/intervals, 2*rz/intervals
    error = max(time["margins"])+tail
    chords = [curvature(grid, values, error, j, box, cap)*step**2/8
              for j, step in enumerate((dy, dz))]
    centers = [(103+ry-i*dy, 81-rz+j*dz)
               for i in range(intervals+1) for j in range(intervals+1)]
    # The two extreme placements propose directions only. A poor choice
    # can widen a bracket but cannot exclude any admissible registration.
    optimistic = project(grid, centers[-1], values, 0, cap, radius)
    adverse = project(grid, centers[0], values, 0, cap, radius)
    options = time["tiles"], time["margins"], tail, cap, radius
    favorable = min(min(floors(grid, p, optimistic, *options)) for p in centers)-sum(chords)
    robust = min(floors(grid, centers[0], adverse, *options))
    upper, single = feasible(grid, centers[-1:], values[0], tail, levels)
    joint, common = feasible(grid, centers, values[0], tail, levels)
    worst = upward(Q(joint)+sum(chords))
    if favorable > min(upper, worst) or robust > worst:
        raise ArithmeticError("inconsistent placement bounds")
    return dict(n=n, y_um=y_um, z_um=z_um, cells=cells, rate_ppm=rate_ppm,
                rate_cells=rate_cells, intervals=intervals, levels=levels,
                minimum_peak_nm=[-upward(-max(Q(0), favorable)), min(upper, worst)],
                fixed_fit_worst_nm=[-upward(-max(Q(0), favorable, robust)), worst],
                chord_nm=list(map(upward, chords)), clock_chord_nm=upward(max(time["margins"])),
                trial_yz_um=[-y_um, z_um], trial_delay_us=0, trial_rate_ppm=-rate_ppm, single_upper_nm=upper,
                single_witness=single, common_witness=common)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    from inspect import signature
    for key, parameter in signature(study).parameters.items():
        parser.add_argument("--"+key.replace("_", "-"), type=int, default=parameter.default)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
