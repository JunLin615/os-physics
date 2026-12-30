"""Rational geometry and dual recheck for the consumed eighth pulse."""
import argparse
from fractions import Fraction as Q
import json
from math import isqrt

import numpy as np

from os_physics.base_probe_cap import _integral, _partition
from os_physics.base_probe_patch import clip, cross
from os_physics.base_probe_vector import _trial
from os_physics.mesh import solve as mesh
from .base_probe_wave_drag import SIZE
from .base_probe_wave_offset import traces


def norm_upper(v):
    scale = 10**24
    square = sum(x*x for x in v)*scale**2
    return Q(1+isqrt(square.numerator//square.denominator), scale) if square else Q(0)


def geometry(grid):
    """Exact area fractions, mm offsets and interpolation at each triangle corner."""
    nodes = grid["node_sets"]["x+"]
    coords = [tuple(Q(x)*1000-a for x, a in zip(grid["nodes_m"][i][1:], (103, 81), strict=True))
              for i in nodes]
    box = [(-24, -4), (24, -4), (24, 4), (-24, 4)]
    areas, positions, interpolation = [], [], []
    for face in grid["faces"]["x+"]:
        ids = [nodes.index(i) for i in face]
        tri = [coords[i] for i in ids]
        area = cross(*tri)
        if area <= 0:
            raise ArithmeticError("expected positive face")
        poly = clip(tri, box)
        for j in range(2, len(poly)):
            piece = [poly[0], poly[j-1], poly[j]]
            fraction = cross(*piece)/(2*48*8)
            if not fraction:
                continue
            areas.append(fraction)
            positions.append(piece)
            for point in piece:
                weights = [Q(0)]*len(nodes)
                for i, node in enumerate(ids):
                    weights[node] = cross(tri[i-2], tri[i-1], point)/area
                if min(weights) < 0 or sum(weights) != 1:
                    raise ArithmeticError("outside face")
                interpolation.append(weights)
    if min(areas) <= 0 or sum(areas) != 1:
        raise ArithmeticError("incomplete face partition")
    return areas, np.array(positions, object), np.array(interpolation, object)


def support(values, areas, cap):
    """Any level yields a lower bound. Find one by approximate area bisection."""
    rows = values.reshape(-1, 3)
    lo, hi = float(min(values)), float(max(values))
    mass = np.asarray(areas, float)
    a, b, c = np.sort(np.asarray(rows, float), axis=1).T
    for _ in range(36):
        x = (lo+hi)/2
        fraction = np.asarray(c <= x, float)
        for j in np.flatnonzero((a < x) & (x < c)):
            if x <= b[j]:
                fraction[j] = (x-a[j])**2/((b[j]-a[j])*(c[j]-a[j]))
            else:
                fraction[j] = 1-(c[j]-x)**2/((c[j]-b[j])*(c[j]-a[j]))
        if fraction @ mass < 1/float(cap):
            lo = x
        else:
            hi = x
    level = Q(hi)
    return level-cap*sum(a*_integral(row, level) for a, row in zip(areas, rows, strict=True))


def rational(a):
    return np.vectorize(Q, otypes=[object])(a)


def study(n=26, cells=16, divisions=8, cap=12, radius_mm=10, mirror=""):
    if any(type(x) is not int or x < 1 for x in (cells, divisions, cap, radius_mm)):
        raise ValueError("positive counts, cap and radius required")
    grid = mesh([n, 2, 2], list(SIZE), "bench", mirror_axes=mirror)
    shifts = np.linspace(0., 20.e-6, cells+1)
    values, margins, tail = traces(n, 2, shifts, mirror=mirror)
    areas, points, weights = geometry(grid)
    template = rational(_partition(divisions).sum(axis=1))/(3*divisions)
    centers = (template @ points).reshape(-1, 2)
    sub = (template @ weights.reshape(len(areas), 3, -1)).reshape(len(centers), -1)
    masses = [a/divisions**2 for a in areas for _ in template]
    readings = np.einsum("sn,ntgi->tsgi", sub.astype(float), values)
    trials = [_trial(row, masses, Q(cap), 20, centers.astype(float), radius_mm)
              for row in readings]
    # Freeze the floating nodal traces, tail and time margins as exact inputs.
    exact = rational(values.transpose(1, 0, 2, 3).reshape(len(shifts), len(weights.T), -1))
    floors = []
    for j, margin in enumerate(margins):
        floor = Q(0)
        for *_, direction, tilt in trials[j:j+2]:
            d = rational(direction)
            d /= max(Q(1), sum(map(norm_upper, d)))
            t = rational(tilt)
            offset = points.reshape(-1, 2) @ t-radius_mm*norm_upper(t)
            for_end = [support(weights @ (v @ d.ravel())+offset, areas, cap)
                       for v in exact[j:j+2]]
            floor = max(floor, min(for_end)-Q(margin)-Q(tail))
        floors.append(floor)
    upper = None
    for j, (_, w, *_) in enumerate(trials):
        if sum(w) != 1 or any(not 0 <= x <= cap*m for x, m in zip(w, masses, strict=True)):
            raise ArithmeticError("invalid trial weights")
        centroid = w @ centers
        if sum(x*x for x in centroid) > radius_mm**2:
            continue
        errors = ((w @ sub) @ exact[j]).reshape(-1, 3)
        peak = max(map(norm_upper, errors))+Q(tail)
        if upper is None or peak < upper:
            upper, witness = peak, j
    lower = min(floors)
    if upper is None or upper < lower:
        raise ArithmeticError("no consistent exact witness")
    return dict(n=n, cells=cells, divisions=divisions, cap=cap, radius_mm=radius_mm, mirror=mirror,
                triangles=len(areas), minimum_peak_nm=[float(lower), float(upper)],
                witness_us=float(shifts[witness]*1.e6), chord_nm=float(max(margins)), tail_nm=float(tail),
                above_10_nm=bool(lower > 10), below_10_nm=bool(upper < 10))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=26)
    parser.add_argument("--cells", type=int, default=16)
    parser.add_argument("--divisions", type=int, default=8)
    parser.add_argument("--cap", type=int, default=12)
    parser.add_argument("--radius-mm", type=int, default=10)
    parser.add_argument("--mirror", default="")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
