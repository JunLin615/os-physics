"""Continuous translation uncertainty for one shared physical aperture."""
import argparse
from fractions import Fraction as Q
import json

from os_physics.base_probe_patch import clip, cross
from .base_probe_clock_box import positioned, prepare
from .base_probe_gap import upward
from .base_probe_wave_audit import norm_upper
from .base_probe_wave_drag import EDGES


def extent(direction, radius):
    width, height = (24+radius, 4) if direction == 0 else (24, 4+radius)
    distance = min(103-width, 81-height, 137-width, 99-height)
    if distance <= 0 or 120**2+distance**2 <= 1920*(1000*Q(EDGES[-1]))**2:
        raise ValueError("swept target must precede lateral arrival")
    return [(-width, -height), (width, -height), (width, height), (-width, height)]


def sensitivity(time, direction, box):
    """Euclidean vector slope per mm along one Cartesian axis on every touched face."""
    slope = Q(0)
    error = time["tail"]+max(time["margins"])
    for grid, values in zip(time["grids"], time["traces"], strict=True):
        nodes = grid["node_sets"]["x+"]
        for face in grid["faces"]["x+"]:
            tri = [(1000*grid["nodes_m"][i][1]-103, 1000*grid["nodes_m"][i][2]-81) for i in face]
            poly = clip(tri, box)
            if not any(cross(poly[0], poly[j-1], poly[j]) for j in range(2, len(poly))):
                continue
            edge, = [i for i in range(3) if tri[i-1][1-direction] == tri[i][1-direction]]
            length = abs(tri[edge][direction]-tri[edge-1][direction])
            difference = values[:, nodes.index(face[edge])]-values[:, nodes.index(face[edge-1])]
            worst = max(map(norm_upper, difference.reshape(-1, 3)))
            slope = max(slope, (worst+2*error)/length)
    return slope


def study(axis="y", radius_um=1000, intervals=2, cells=8, divisions=4, n=26):
    if (axis not in ("y", "z") or type(radius_um) is not int or radius_um <= 0
            or type(intervals) is not int or intervals <= 0):
        raise ValueError("choose y or z, positive integer radius in microns and interval count")
    radius = Q(radius_um, 1000)
    direction = "yz".index(axis)
    box = extent(direction, radius)
    time = prepare([(n, 2, "")], cells, True, 0, 1, True)
    slope = sensitivity(time, direction, box)
    step = 2*radius/intervals
    rows = []
    for i in range(intervals+1):
        offset = i*step-radius
        center = [Q(103), Q(81)]
        center[direction] += offset
        result = positioned(divisions, 12, 10, center, **time)
        lo, hi = result["minimum_peak_nm"]
        rows.append(dict(shift_mm=str(offset), minimum_peak_nm=[lo, hi]))
    bounds = [list(map(Q, row["minimum_peak_nm"])) for row in rows]
    low = min(max(a[0]-slope*step, b[0]-slope*step, (a[0]+b[0]-slope*step)/2)
              for a, b in zip(bounds[:-1], bounds[1:], strict=True))
    best = min(range(len(bounds)), key=lambda j: bounds[j][1])
    trials = [row[1]+slope*max(j, intervals-j)*step for j, row in enumerate(bounds)]
    fixed = min(range(len(trials)), key=trials.__getitem__)
    return dict(axis=axis, radius_um=radius_um, intervals=intervals, n=n, cells=cells,
                divisions=divisions, slope_nm_mm=upward(slope), positions=rows,
                minimum_peak_nm=[-upward(-max(Q(0), low)), float(bounds[best][1])],
                best_trial_shift_mm=rows[best]["shift_mm"], fixed_trial_shift_mm=rows[fixed]["shift_mm"],
                fixed_fit_worst_nm=[float(max(row[0] for row in bounds)), upward(trials[fixed])])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--axis", choices=["y", "z"], default="y")
    for name, default in (("radius-um", 1000), ("intervals", 2), ("cells", 8), ("divisions", 4), ("n", 26)):
        parser.add_argument("--"+name, type=int, default=default)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
