"""Joint continuous gate delay and point placement on the used eighth pulse."""
import argparse
import json
from math import hypot

import numpy as np

from os_physics.mesh import solve as mesh
from .base_probe_wave_direct import direct
from .base_probe_wave_drag import EDGES, POINT, SIZE, SPEED, modes
from .base_probe_wave_locus import clip, minimum


def traces(n, k, offsets):
    """Shift prediction gates, keeping the original synthetic target and lag history."""
    times = EDGES[None]+offsets[:, None]
    edges, indices = np.unique(times.ravel(), return_inverse=True)
    indices = indices.reshape(times.shape)
    slopes = []
    means, bound, _ = direct(n, k, edges=edges, slope_bounds=slopes)
    area = np.cumsum(means*np.diff(edges)[None, :, None], axis=1)
    area = np.pad(area, ((0, 0), (1, 0), (0, 0)))
    readings = np.diff(area[:, indices], axis=2)/np.diff(EDGES)[None, None, :, None]
    reference, tail = modes()
    error = (readings-reference)*1e9
    slopes = np.array(slopes)
    margins = []
    for a, b, h in zip(indices[:-1], indices[1:], np.diff(offsets), strict=True):
        endpoint = np.array([slopes[i:j].max(axis=0) for i, j in zip(a, b, strict=True)])
        second = (endpoint[:-1]+endpoint[1:])/np.diff(EDGES)[:, None, None]
        margins.append(np.linalg.norm(second, axis=-1).max()*h*h*1e9/8)
    return error, np.array(margins), np.linalg.norm(bound+tail, axis=-1).max()*1e9


def study(n=12, k=2, delay_us=20., cells=8, y_mm=24., z_mm=4., limit=40):
    radius = np.array([y_mm, z_mm])*.001
    lo, hi = POINT[1:]-radius, POINT[1:]+radius
    distance = min(*lo, *np.subtract(SIZE[1:], hi))
    if (not np.all(radius > 0) or distance <= 0
            or hypot(SIZE[0], distance)/SPEED[0] <= EDGES[-1]):
        raise ValueError("target region must precede side arrival")
    if (type(cells) is not int or cells <= 0 or not 0 < delay_us <= 250
            or type(limit) is not int or limit <= 0):
        raise ValueError("positive counts and delay up to 250 us required")
    offsets = np.linspace(0., delay_us*1e-6, cells+1)
    values, margins, tail = traces(n, k, offsets)
    grid = mesh([n, k, k], list(SIZE), "bench")
    nodes = grid["node_sets"]["x+"]
    ids = np.full(len(grid["nodes_m"]), -1)
    ids[nodes] = np.arange(len(nodes))
    coords = np.asarray(grid["nodes_m"])[:, 1:]
    lower, upper, worst = np.inf, np.inf, 0.
    for face in grid["faces"]["x+"]:
        triangle = coords[face]
        bary = clip(triangle, lo, hi)
        if not len(bary):
            continue
        points = bary @ triangle
        field = np.einsum("ij,jtgd->tigd", bary, values[ids[face]])
        worst = max(worst, np.linalg.norm(field, axis=-1).max())
        for j, v in enumerate(field):
            _, peak, weights, _ = minimum(v, .0001, limit)
            if peak < upper:
                upper, location, delay = peak, weights @ points, offsets[j]
                witness = np.einsum("v,vgi->gi", weights, v)
            if j:
                # Relax a single point and time into arbitrary joint weights.
                pair = np.concatenate((field[j-1], v))
                floor, _, _, _ = minimum(pair, .0001, limit)
                lower = min(lower, floor-margins[j-1])
    if not np.isfinite(upper):
        raise ArithmeticError("no tip coverage")
    return dict(cells=[n, k, k], delay_us=delay_us, intervals=cells,
                half_width_mm=[y_mm, z_mm], modal_and_time_nm=float(tail),
                chord_max_nm=float(max(margins)),
                minimum_peak_nm=[float(max(0., lower-tail)), float(upper+tail)],
                maximum_peak_nm=[float(max(0., worst-tail)), float(worst+tail+max(margins))],
                witness_delay_us=float(delay*1e6), witness_yz_m=location.tolist(),
                witness_errors_nm=witness.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=12)
    parser.add_argument("--k", type=int, default=2)
    parser.add_argument("--delay-us", type=float, default=20.)
    parser.add_argument("--cells", type=int, default=8)
    parser.add_argument("--y-mm", type=float, default=24.)
    parser.add_argument("--z-mm", type=float, default=4.)
    parser.add_argument("--limit", type=int, default=40)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
