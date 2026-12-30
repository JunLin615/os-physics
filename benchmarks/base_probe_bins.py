"""Synthetic strip calibration on the consumed eighth pulse."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np

from os_physics.base_probe_bins import projected_lower
from os_physics.base_probe_cap import _partition
from os_physics.base_probe_vector import _trial
from os_physics.base_probe_patch import clip, cross
from .base_probe_clock_box import prepare
from .base_probe_gap import upward
from .base_probe_placement_joint import curvature
from .base_probe_registration import project
from .base_probe_wave_audit import norm_upper, overlay, rational
from .base_probe_local_fit import replay


def split(points, count):
    """Clip each source triangle to detector strips along y, preserving affine values."""
    groups = []
    for j in range(count):
        left, right = Q(48*j, count)-24, Q(48*(j+1), count)-24
        strip = [(left, -4), (right, -4), (right, 4), (left, 4)]
        group = []
        for i, face in enumerate(points):
            poly = clip(face.tolist(), strip)
            for k in range(2, len(poly)):
                tri = [poly[0], poly[k-1], poly[k]]
                area = cross(*tri)/(2*48*8)
                if area:
                    basis = [[cross(face[m-2], face[m-1], p)/cross(*face)
                              for m in range(3)] for p in tri]
                    group.append((area, i, np.array(basis)))
        if sum(a for a, _, _ in group) != Q(1, count):
            raise ArithmeticError("incorrect strip coverage")
        groups.append(group)
    return groups


def fractions(witness, count):
    """Replay strip fractions from the registration benchmark's triangular density."""
    if type(count) is not int or count < 1:
        raise ValueError("positive strip count")
    amounts = [Q(0)]*count
    for piece in witness:
        p = [tuple(map(Q, row)) for row in piece["corners_mm"]]
        for i in range(count):
            a, b = Q(i*48, count)-24, Q((i+1)*48, count)-24
            poly = clip(p, [(a, -4), (b, -4), (b, 4), (a, 4)])
            area = sum(cross(poly[0], poly[j-1], poly[j]) for j in range(2, len(poly)))
            amounts[i] += Q(piece["mass"])*area/cross(*p)
    if sum(amounts) != 1:
        raise ValueError("expect a normalized witness in the aperture")
    return amounts


def constrained(grid, values, tail, count, low, high, divisions):
    _, points, (mapping,) = overlay([grid], (102, Q(406, 5)))
    field = (mapping @ values[0]).reshape(len(points), 3, -1)
    template = rational(_partition(divisions))/divisions
    areas, cells, means, bins = [], [], [], []
    for group in split(points, count):
        start = len(areas)
        for area, index, basis in group:
            weights = template @ basis
            areas.extend([area/len(template)]*len(template))
            cells.extend(weights @ points[index])
            means.extend((weights.sum(1)/3) @ field[index])
        bins.append((range(start, len(areas)), low, high))
    scores = np.asarray(means, float).reshape(len(areas), -1, 3)
    centers = np.asarray(cells, float).mean(1)
    _, mass, _, dual, tilt = _trial(scores, areas, Q(12), 30, centers, 10, bins=bins)
    d, t = rational(dual), rational(tilt)
    d /= max(Q(1), sum(map(norm_upper, d)))
    witness = [dict(mass=str(w), corners_mm=p.astype(str).tolist())
               for w, p in zip(mass, cells, strict=True) if w]
    upper = replay(points, field, witness, tail)
    amounts = fractions(witness, count)
    if any(not low <= x <= high for x in amounts):
        raise ArithmeticError("trial violates strip mass constraints")
    return values @ d.ravel(), t, dict(witness=witness, strip_mass=list(map(str, amounts)),
                                      trial_peak_nm=upper, divisions=divisions)


def study(count=4, tolerance_pct=10, cells=8, n=26, divisions=0):
    if type(count) is not int or count < 1 or type(tolerance_pct) is not int or tolerance_pct < 0:
        raise ValueError("positive strip count and nonnegative relative tolerance")
    time = prepare([(n, 2, "")], cells, True, 100, 1, True)
    grid, = time["grids"]
    values, = time["traces"]
    tail = time["tail"]
    box = [(-25, Q(-21, 5)), (25, Q(-21, 5)), (25, Q(21, 5)), (-25, Q(21, 5))]
    error = max(time["margins"])+tail
    margin = sum(curvature(grid, values, error, j, box, 12)*step**2/8
                 for j, step in enumerate((Q(1), Q(1, 5))))
    low = max(Q(0), Q(100-tolerance_pct, 100*count))
    high = min(Q(1), Q(100+tolerance_pct, 100*count))
    if type(divisions) is not int or divisions < 0:
        raise ValueError("nonnegative integer divisions")
    if divisions:
        field, tilt, details = constrained(grid, values, tail, count, low, high, divisions)
    else:
        field, _ = project(grid, (102, Q(406, 5)), values, 0, 1, 10)
        tilt, details = np.array([Q(0), Q(0)]), {}
    floors = []
    for y in (102, 103, 104):
        for z in (Q(404, 5), Q(81), Q(406, 5)):
            _, points, (weights,) = overlay([grid], (y, z))
            groups = split(points, count)
            lower = []
            for row in field:
                scores = (weights @ row).reshape(-1, 3)+points @ tilt-10*norm_upper(tilt)
                pieces = [[(a, basis @ scores[i]) for a, i, basis in group] for group in groups]
                lower.append(projected_lower(pieces, [(low, high)]*count, 12))
            floors.append(min(min(lower[i] for i in ids)-m-tail
                              for ids, m in zip(time["tiles"], time["margins"], strict=True)))
    bound = max(Q(0), min(floors)-margin)
    if divisions and bound > details["trial_peak_nm"]:
        raise ArithmeticError("inconsistent strip bounds")
    return dict(n=n, count=count, cells=cells, placement_chord_nm=upward(margin), **details,
                tolerance_pct=tolerance_pct, strip_bounds=list(map(str, [low, high])),
                minimum_peak_lower_nm=-upward(-bound), above_10_nm=bool(bound > 10))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key, default in (("count", 4), ("tolerance-pct", 10), ("cells", 8), ("n", 26), ("divisions", 0)):
        parser.add_argument("--"+key, type=int, default=default)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
