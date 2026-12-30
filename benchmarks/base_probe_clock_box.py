"""Bound the used eighth aperture on ideal P1 meshes against one fixed target."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np

from os_physics.mesh import solve as mesh
from .base_probe_gap import upward
from .base_probe_wave_audit import fit, overlay, rational
from .base_probe_wave_defect import study as defect
from .base_probe_wave_drag import EDGES, SIZE, green


def ideal_grid(n, k, mirror):
    grid = mesh([n, k, k], list(SIZE), "bench", mirror_axes=mirror)
    for i in grid["node_sets"]["x+"]:
        j = i//(n+1)
        grid["nodes_m"][i][1:] = [Q(24*(j % (k+1)), 100*k), Q(18*(j//(k+1)), 100*k)]
    return grid


def clock(cells, rate_ppm, rate_cells):
    """One- or two-dimensional clock boxes and chord factors per unit speed."""
    if (type(rate_ppm) is not int or not 0 <= rate_ppm <= 10000
            or type(rate_cells) is not int or rate_cells <= 0):
        raise ValueError("integer rate radius from 0 to 10000 ppm and positive cell count")
    step = Q(1, 50000*cells)
    radius = Q(rate_ppm, 10**6)
    rate_step = 2*radius/rate_cells
    shifts = [j*step for j in range(cells+1)]
    if radius:
        knots = [j*rate_step-radius for j in range(rate_cells+1)]
        shifts = [d for d in shifts for _ in knots]
        rates = knots*(cells+1)
        ids = np.arange(len(shifts)).reshape(cells+1, rate_cells+1)
        tiles = np.array([ids[i:i+2, j:j+2].ravel() for i in range(cells) for j in range(rate_cells)])
    else:
        rates = [Q(0)]*len(shifts)
        tiles = np.column_stack((np.arange(cells), np.arange(cells)+1))
    edges = list(map(Q, EDGES))
    # Bound the delay and rate second derivatives separately.
    factor = max((2*step**2+(a*a+b*b+2*(b-a)*b)*rate_step**2)/(8*(b-a)*(1-radius))
                 for a, b in zip(edges[:-1], edges[1:], strict=True))
    return shifts, rates, tiles, factor


def local_chords(pieces, tiles, shifts, rates, times):
    """Use only intervals intersecting each swept endpoint or full gate."""
    def peak(a, b):
        return max(speed for left, right, speed in pieces if left <= b and right >= a)

    margins = []
    for ids in tiles:
        edges = list(zip(*(times[i] for i in ids), strict=True))
        speed = [peak(min(row), max(row)) for row in edges]
        delay = max(shifts[i] for i in ids)-min(shifts[i] for i in ids)
        rate = max(rates[i] for i in ids)-min(rates[i] for i in ids)
        stretch = 1+min(rates[i] for i in ids)
        bound = Q(0)
        for j in range(len(edges)-1):
            a, b = Q(EDGES[j]), Q(EDGES[j+1])
            u, v = speed[j:j+2]
            gate = peak(min(edges[j]), max(edges[j+1]))
            numerator = ((u+v)*delay**2+(a*a*u+b*b*v+2*(b-a)*b*gate)*rate**2)
            bound = max(bound, numerator/(8*(b-a)*stretch))
        margins.append(bound*10**9)
    return margins


def prepare(meshes, cells, green_bound, rate_ppm, rate_cells, local):
    """Reusable time traces before choosing an aperture registration."""
    if not meshes or type(cells) is not int or cells <= 0:
        raise ValueError("provide meshes and positive delay count")
    grids = [ideal_grid(*row) for row in meshes]
    shifts, rates, tiles, factor = clock(cells, rate_ppm, rate_cells)
    times = [[Q(t)*(1+r)+d for t in EDGES] for d, r in zip(shifts, rates, strict=True)]
    rounded = np.array([[upward(x) for x in group] for group in times])
    edges, index = np.unique(rounded.ravel(), return_inverse=True)
    index = index.reshape(rounded.shape)
    drift = max(Q(y)-x for a, b in zip(times, rounded, strict=True)
                for x, y in zip(a, b, strict=True))
    if green_bound:
        from .base_probe_green_box import study as reference
        check = reference()
        target = np.asarray(check["reference_m"])
    else:
        target = green(48)
    readings = rational(target).ravel()
    fields, margins, tail = [], [Q(0)]*len(tiles), Q(0)
    for n, k, mirror in meshes:
        trial = {}
        defect(n, k, mirror, edges=edges, trace=trial)
        speed = trial["speed_m_s"]
        bounds = [speed*factor*10**9]*len(tiles)
        if local:
            bounds = local_chords(trial["piece_speeds"], tiles, shifts, rates, times)
        margins = list(map(max, margins, bounds))
        tail = max(tail, (trial["error_m"]+speed*drift)*10**9)
        prefix = np.pad(np.cumsum(trial["areas"], axis=0), ((1, 0), (0, 0)))
        integrals = np.diff(prefix[index], axis=1)
        widths = np.diff(rational(rounded), axis=1)
        means = (integrals/widths[:, :, None]).reshape(len(shifts), -1, (k+1)**2, 3)
        nodes = means.transpose(0, 2, 1, 3).reshape(len(shifts), (k+1)**2, -1)
        fields.append((nodes-readings)*10**9)
    if green_bound:
        tail += Q(check["difference_nm"])
    metadata = dict(fixed_reference_m=target.tolist(), shift_step_s=str(Q(1, 50000*cells)),
                    rate_cells=rate_cells if rate_ppm else 0, local=local)
    if green_bound:
        metadata["green_error_nm"] = check["difference_nm"]
    return dict(grids=grids, traces=fields, metadata=metadata, meshes=meshes, cells=cells,
                rate_ppm=rate_ppm, shifts=shifts, rates=rates, tiles=tiles, margins=margins, tail=tail)


def positioned(divisions, cap, radius_mm, center, *, grids, traces, metadata, **options):
    if any(type(x) is not int or x < 1 for x in (divisions, cap, radius_mm)):
        raise ValueError("provide positive subdivisions, cap and radius")
    areas, points, maps = overlay(grids, center)
    fields = [w @ values for w, values in zip(maps, traces, strict=True)]
    result = fit(divisions=divisions, cap=cap, radius_mm=radius_mm, areas=areas, points=points,
                 fields=fields, **options)
    result.update(metadata)
    return result


def study(meshes, cells=32, divisions=8, cap=12, radius_mm=10, *, green_bound=False,
          rate_ppm=0, rate_cells=4, local=False):
    time = prepare(meshes, cells, green_bound, rate_ppm, rate_cells, local)
    return positioned(divisions, cap, radius_mm, (103, 81), **time)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=32)
    parser.add_argument("--divisions", type=int, default=8)
    parser.add_argument("--rate-ppm", type=int, default=0)
    parser.add_argument("--rate-cells", type=int, default=4)
    parser.add_argument("--local", action="store_true")
    parser.add_argument("--green-bound", action="store_true")
    parser.add_argument("--pair", action="store_true")
    args = parser.parse_args()
    jobs = [(28, 2, ""), (40, 2, "x")] if args.pair else [(26, 2, "")]
    print(json.dumps(study(jobs, args.cells, args.divisions, green_bound=args.green_bound,
                           rate_ppm=args.rate_ppm, rate_cells=args.rate_cells, local=args.local), allow_nan=False))
