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
from .base_probe_wave_offset import affine, traces


def norm_upper(v):
    scale = 10**24
    square = sum(x*x for x in v)*scale**2
    return Q(1+isqrt(square.numerator//square.denominator), scale) if square else Q(0)


def faces(grid, center=(103, 81)):
    nodes = grid["node_sets"]["x+"]
    coords = [tuple(Q(x)*1000-a for x, a in zip(grid["nodes_m"][i][1:], center, strict=True))
              for i in nodes]
    box = [(-24, -4), (24, -4), (24, 4), (-24, 4)]
    for face in grid["faces"]["x+"]:
        ids = [nodes.index(i) for i in face]
        tri = [coords[i] for i in ids]
        area = cross(*tri)
        if area <= 0:
            raise ArithmeticError("expected positive face")
        poly = clip(tri, box)
        if any(cross(poly[0], poly[j-1], poly[j]) > 0 for j in range(2, len(poly))):
            yield poly, (tri, ids, area, len(nodes))


def overlay(grids, center=(103, 81), *, centers=None):
    """Intersect all face partitions in exact aperture coordinates."""
    if centers is None:
        centers = [center]*len(grids)
    polygons = [(poly, [basis]) for poly, basis in faces(grids[0], centers[0])]
    for grid, location in zip(grids[1:], centers[1:], strict=True):
        polygons = [(clip(poly, tri), bases+[basis])
                    for tri, basis in faces(grid, location) for poly, bases in polygons if len(poly) >= 3]
    areas, positions = [], []
    interpolation = [[] for _ in grids]
    for poly, bases in polygons:
        for j in range(2, len(poly)):
            piece = [poly[0], poly[j-1], poly[j]]
            fraction = cross(*piece)/(2*48*8)
            if not fraction:
                continue
            areas.append(fraction)
            positions.append(piece)
            for rows, (tri, ids, area, count) in zip(interpolation, bases, strict=True):
                for point in piece:
                    weights = [Q(0)]*count
                    for i, node in enumerate(ids):
                        weights[node] = cross(tri[i-2], tri[i-1], point)/area
                    if min(weights) < 0 or sum(weights) != 1:
                        raise ArithmeticError("outside face")
                    rows.append(weights)
    if min(areas) <= 0 or sum(areas) != 1:
        raise ArithmeticError("incomplete face partition")
    return areas, np.array(positions, object), [np.array(w, object) for w in interpolation]


def geometry(grid):
    areas, points, (weights,) = overlay([grid])
    return areas, points, weights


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


def study(n=26, cells=16, divisions=8, cap=12, radius_mm=10, mirror="", *, k=2):
    result = joint([(n, k, mirror)], cells, divisions, cap, radius_mm)
    return dict(n=n, k=k, mirror=mirror, **result)


def joint(meshes, cells=4, divisions=4, cap=12, radius_mm=10, rate_ppm=0.):
    if not meshes or any(type(x) is not int or x < 1 for x in (cells, divisions, cap, radius_mm)):
        raise ValueError("provide meshes and positive counts, cap and radius")
    grids = [mesh([n, k, k], list(SIZE), "bench", mirror_axes=m) for n, k, m in meshes]
    areas, points, maps = overlay(grids)
    shifts = np.linspace(0., 20.e-6, cells+1)
    if not 0 <= rate_ppm <= 1.e4:
        raise ValueError("rate radius must lie in 0 to 10000 ppm")
    tiles = np.column_stack((np.arange(cells), np.arange(cells)+1))
    rates = np.zeros_like(shifts)
    if rate_ppm:
        knots = np.linspace(-rate_ppm*1.e-6, rate_ppm*1.e-6, cells+1)
        shifts, rates = np.repeat(shifts, cells+1), np.tile(knots, cells+1)
        ids = np.arange(len(shifts)).reshape(cells+1, cells+1)
        tiles = np.array([ids[i:i+2, j:j+2].ravel() for i in range(cells) for j in range(cells)])
    fields, margins, tail = [], np.zeros(len(tiles)), 0.
    for (n, k, mirror), weights in zip(meshes, maps, strict=True):
        if rate_ppm:
            values, chord, error = affine(n, k, shifts, rates, tiles, mirror)
        else:
            values, chord, error = traces(n, k, shifts, mirror=mirror)
        # Freeze nodal traces before interpolation on the common partition.
        nodes = rational(values.transpose(1, 0, 2, 3).reshape(len(shifts), len(weights.T), -1))
        fields.append(weights @ nodes)
        margins = np.maximum(margins, chord)
        tail = max(tail, error)
    return fit(meshes, cells, divisions, cap, radius_mm, rate_ppm, areas, points, shifts, rates,
               tiles, fields, margins, tail)


def fit(meshes, cells, divisions, cap, radius_mm, rate_ppm, areas, points, shifts, rates,
        tiles, fields, margins, tail):
    from .base_probe_gap import upward

    exact = np.concatenate(fields, axis=-1)
    template = rational(_partition(divisions).sum(axis=1))/(3*divisions)
    centers = (template @ points).reshape(-1, 2)
    masses = [a/divisions**2 for a in areas for _ in template]
    corners = exact.astype(float).reshape(len(shifts), len(areas), 3, -1)
    readings = (template.astype(float) @ corners).reshape(len(shifts), len(masses), -1, 3)
    trials = [_trial(row, masses, Q(cap), 20, centers.astype(float), radius_mm)
              for row in readings]
    floors = []
    for ids, margin in zip(tiles, margins, strict=True):
        floor = Q(0)
        for index in ids:
            direction, tilt = trials[index][-2:]
            d = rational(direction)
            d /= max(Q(1), sum(map(norm_upper, d)))
            t = rational(tilt)
            offset = points.reshape(-1, 2) @ t-radius_mm*norm_upper(t)
            for_end = [support(v @ d.ravel()+offset, areas, cap)
                       for v in exact[ids]]
            floor = max(floor, min(for_end)-Q(margin)-Q(tail))
        floors.append(floor)
    upper = None
    for j, (_, w, *_) in enumerate(trials):
        if sum(w) != 1 or any(not 0 <= x <= cap*m for x, m in zip(w, masses, strict=True)):
            raise ArithmeticError("invalid trial weights")
        centroid = w @ centers
        if sum(x*x for x in centroid) > radius_mm**2:
            continue
        corner_mass = np.reshape(w, (len(areas), -1)) @ template
        errors = (corner_mass.ravel() @ exact[j]).reshape(-1, 3)
        peak = max(map(norm_upper, errors))+Q(tail)
        if upper is None or peak < upper:
            upper, witness = peak, j
            locations = [dict(mass=str(x), offset_mm=list(map(str, p)))
                         for x, p in zip(w, centers, strict=True) if x]
            peaks = [float(max(map(norm_upper, row))+Q(tail)) for row in np.split(errors, len(meshes))]
    lower = min(floors)
    if upper is None or upper < lower:
        raise ArithmeticError("no consistent exact witness")
    return dict(meshes=meshes, witness_peaks_nm=peaks, witness=locations, cells=cells, divisions=divisions,
                cap=cap, radius_mm=radius_mm,
                triangles=len(areas), minimum_peak_nm=[-upward(-lower), upward(upper)],
                rate_ppm=rate_ppm, witness_ppm=float(rates[witness]*1.e6),
                witness_us=float(shifts[witness]*1.e6), chord_nm=upward(Q(max(margins))), tail_nm=upward(Q(tail)),
                above_10_nm=bool(lower > 10), below_10_nm=bool(upper < 10))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=26)
    parser.add_argument("--cells", type=int, default=16)
    parser.add_argument("--divisions", type=int, default=8)
    parser.add_argument("--cap", type=int, default=12)
    parser.add_argument("--radius-mm", type=int, default=10)
    parser.add_argument("--k", type=int, default=2)
    parser.add_argument("--mirror", default="")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
