"""Adaptive feasible capped detector on exact end-face triangles."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np

from os_physics.base_probe_cap import _partition
from os_physics.base_probe_patch import clip, cross
from os_physics.base_probe_vector import _trial
from .base_probe_clock_box import prepare
from .base_probe_gap import upward
from .base_probe_placement_box import extent
from .base_probe_wave_audit import norm_upper, overlay, rational, support


def refine(areas, points, fields, mask):
    """Bisect all sides of selected triangles. Density can jump at hanging nodes."""
    template = rational(_partition(2))/2
    def split(values):
        pieces = template @ values[mask, None]
        return np.concatenate([values[~mask], pieces.reshape(-1, *values.shape[1:])])
    return np.r_[areas[~mask], np.repeat(areas[mask]/4, 4)], split(points), split(fields)


def solve(areas, points, fields, tail, levels, cap=12, radius=10):
    """Refine around a trial cut level. Recheck on original affine fields."""
    raw_areas, raw_points, raw_fields = areas, points, fields
    history = []
    upper = None
    lower = Q(0)
    for i in range(levels+1):
        centers = points.sum(axis=1)/3
        means = fields.sum(axis=1)/3
        _, weights, _, dual, tilt = _trial(
            means.astype(float).reshape(len(areas), -1, 3), list(areas), Q(cap), 32,
            centers.astype(float), radius)
        d = rational(dual)
        d /= max(Q(1), sum(map(norm_upper, d)))
        t = rational(tilt)
        objective = raw_fields @ d.ravel()+raw_points @ t
        lower = max(lower, support(objective.ravel(), raw_areas, cap)-radius*norm_upper(t)-tail)
        if sum(weights) != 1 or any(not 0 <= w <= cap*a for w, a in zip(weights, areas, strict=True)):
            raise ArithmeticError("infeasible masses")
        centroid = weights @ centers
        if sum(x*x for x in centroid) <= radius**2:
            errors = (weights @ means).reshape(-1, 3)
            peak = max(map(norm_upper, errors))+tail
            if upper is None or peak < upper:
                upper = peak
                witness = [dict(mass=str(w), corners_mm=p.astype(str).tolist())
                           for w, p in zip(weights, points, strict=True) if w]
        if upper is None or upper < lower:
            raise ArithmeticError("no consistent witness")
        history.append(dict(triangles=len(areas), lower_nm=-upward(-lower), upper_nm=upward(upper)))
        if i == levels:
            break
        scores = fields.astype(float) @ dual.ravel()+points.astype(float) @ tilt
        order = scores.mean(axis=1).argsort()
        j = np.searchsorted(np.cumsum(areas[order].astype(float))*cap, 1.)
        level = scores[order[min(j, len(order)-1)]].mean()
        mask = (scores.min(axis=1) <= level) & (scores.max(axis=1) >= level)
        areas, points, fields = refine(areas, points, fields, mask)
    return dict(history=history, witness=witness, tail_nm=upward(tail),
                above_10_nm=bool(lower > 10), below_10_nm=bool(upper < 10))


def replay(points, fields, witness, tail, cap=12, radius=10):
    """Independent evaluation on the original triangulation, without LP variables."""
    triangles = []
    measure = sum(cross(*p) for p in points)
    total = Q(0)
    center = np.full(2, Q(0), object)
    errors = np.full(fields.shape[-1], Q(0), object)
    for item in witness:
        w = Q(item["mass"])
        p = rational(np.array(item["corners_mm"]))
        if p.shape != (3, 2) or not 0 < w <= cap*cross(*p)/measure:
            raise ValueError("invalid triangle or mass")
        triangles.append((p.min(axis=0), p.max(axis=0), p.tolist()))
        for face, values in zip(points, fields, strict=True):
            basis = np.array([[cross(face[i-2], face[i-1], x) for i in range(3)] for x in p])
            if basis.min() >= 0:
                errors += w*(basis.sum(axis=0) @ values)/(3*cross(*face))
                break
        else:
            raise ValueError("triangle outside a single original face")
        total += w
        center += w*p.sum(axis=0)/3
    if total != 1 or center @ center > radius**2:
        raise ValueError("invalid normalization or centroid")
    active = []
    for lo, hi, p in sorted(triangles, key=lambda row: row[0][0]):
        active = [(a, b, q) for a, b, q in active if b[0] > lo[0]]
        for a, b, q in active:
            if a[1] < hi[1] and lo[1] < b[1]:
                poly = clip(p, q)
                if any(cross(poly[0], poly[i-1], poly[i]) for i in range(2, len(poly))):
                    raise ValueError("overlapping triangles")
        active.append((lo, hi, p))
    return upward(max(map(norm_upper, errors.reshape(-1, 3)))+tail)


def study(z_um=200, levels=6, n=26):
    if type(z_um) is not int or type(levels) is not int or levels < 0:
        raise ValueError("give integer microns and nonnegative integer depth")
    offset = Q(z_um, 1000)
    extent(1, abs(offset))
    time = prepare([(n, 2, "")], 1, True, 0, 1, True)
    areas, points, (weights,) = overlay(time["grids"], (103, 81+offset))
    values = (weights @ time["traces"][0][0]).reshape(len(areas), 3, -1)
    result = solve(np.array(areas, object), points, values, time["tail"], levels)
    peak = replay(points, values, result["witness"], time["tail"])
    if peak != result["history"][-1]["upper_nm"]:
        raise ArithmeticError("witness replay failed")
    return dict(n=n, z_um=z_um, delay_us=0, replay_nm=peak, **result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--z-um", type=int, default=200)
    parser.add_argument("--levels", type=int, default=6)
    parser.add_argument("--n", type=int, default=26)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
