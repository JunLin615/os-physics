"""Continuous aperture registration using jumps of the directional derivative."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np

from .base_probe_clock_box import prepare
from .base_probe_gap import upward
from .base_probe_placement_box import extent
from .base_probe_wave_audit import fit, norm_upper, overlay


def projection(a, b, direction, box):
    """Length inside the swept box projected perpendicular to translation."""
    start, stop = Q(0), Q(1)
    for j in (0, 1):
        delta = b[j]-a[j]
        if not delta:
            if not box[0][j] <= a[j] <= box[2][j]:
                return Q(0)
        else:
            u, v = sorted((point[j]-a[j])/delta for point in (box[0], box[2]))
            start, stop = max(start, u), min(stop, v)
    return max(Q(0), stop-start)*abs(b[1-direction]-a[1-direction])


def curvature(grid, values, error, direction, box, cap):
    """Bound the slope change of a translated area average per mm²."""
    nodes = grid["node_sets"]["x+"]
    points = {i: (1000*grid["nodes_m"][i][1]-103, 1000*grid["nodes_m"][i][2]-81)
              for i in nodes}
    edges = {}
    total = Q(0)
    for face in grid["faces"]["x+"]:
        j, = [i for i in range(3) if points[face[i-1]][1-direction] == points[face[i]][1-direction]]
        a, b = face[j-1], face[j]
        step = points[b][direction]-points[a][direction]
        slope = (values[:, nodes.index(b)]-values[:, nodes.index(a)])/step
        for i in range(3):
            edge = tuple(sorted([face[i-1], face[i]]))
            if edge not in edges:
                edges[edge] = slope, abs(step)
                continue
            width = projection(points[edge[0]], points[edge[1]], direction, box)
            if width:
                previous, length = edges[edge]
                jump = max(map(norm_upper, (slope-previous).reshape(-1, 3)))
                total += width*(jump+2*error*(1/length+1/abs(step)))
    return total*cap/(48*8)


def study(axis="y", radius_um=1000, intervals=2, cells=8, divisions=4, n=26):
    if (axis not in ("y", "z") or any(type(x) is not int or x < 1
                                       for x in (radius_um, intervals, divisions))):
        raise ValueError("use y or z and positive integer counts and radius in microns")
    radius = Q(radius_um, 1000)
    direction = "yz".index(axis)
    box = extent(direction, radius)
    time = prepare([(n, 2, "")], cells, True, 0, 1, True)
    grid, = time["grids"]
    values, = time["traces"]
    step = 2*radius/intervals
    error = max(time["margins"])+time["tail"]
    cap = 12
    bend = curvature(grid, values, error, direction, box, cap)
    margin = bend*step**2/8
    count = intervals+1
    centers = [[Q(103), Q(81)] for _ in range(count)]
    for i, point in enumerate(centers):
        point[direction] += i*step-radius
    areas, points, maps = overlay([grid]*count, centers=centers)
    fields = [w @ values for w in maps]
    opts = dict(cells=cells, divisions=divisions, cap=cap, radius_mm=10, rate_ppm=0,
                areas=areas, points=points, tail=time["tail"])
    robust = fit(meshes=time["meshes"]*count, shifts=time["shifts"], rates=time["rates"],
                 fields=fields, tiles=time["tiles"], margins=time["margins"], **opts)
    lo, hi = robust["minimum_peak_nm"]
    tiles = [np.r_[ids+i*(cells+1), ids+(i+1)*(cells+1)]
             for i in range(intervals) for ids in time["tiles"]]
    best = fit(meshes=time["meshes"], shifts=time["shifts"]*count, rates=time["rates"]*count,
               fields=[np.concatenate(fields)], tiles=tiles,
               margins=[m+margin for m in time["margins"]]*intervals, **opts)
    return dict(axis=axis, radius_um=radius_um, intervals=intervals, cells=cells, divisions=divisions,
                n=n, triangles=len(areas), curvature_nm_mm2=upward(bend), chord_nm=upward(margin),
                fixed_fit_worst_nm=[lo, upward(Q(hi)+margin)], sample_upper_nm=robust["witness_peaks_nm"],
                minimum_peak_nm=best["minimum_peak_nm"], fixed_delay_us=robust["witness_us"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--axis", choices=["y", "z"], default="y")
    for name, default in (("radius-um", 1000), ("intervals", 2), ("cells", 8), ("divisions", 4), ("n", 26)):
        parser.add_argument("--"+name, type=int, default=default)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
