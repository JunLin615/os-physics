"""Joint continuous gate delay and point placement on the used eighth pulse."""
import argparse
import json
from math import hypot

import numpy as np

from os_physics.mesh import solve as mesh
from .base_probe_wave_direct import direct
from .base_probe_wave_drag import EDGES, POINT, SIZE, SPEED, modes, request
from .base_probe_wave_locus import clip, minimum


def traces(n, k, offsets, stretch=False, *, mirror=""):
    """Shift prediction gates, keeping the original synthetic target and lag history."""
    # In stretch mode offsets are the displacements of the last clock tick.
    speed = EDGES/EDGES[-1] if stretch else np.ones_like(EDGES)
    times = EDGES[None]+offsets[:, None]*speed
    error, tail, slopes, indices = _integrate(n, k, times, mirror)
    edges = np.unique(times)
    margins = []
    for a, b, h in zip(indices[:-1], indices[1:], np.diff(offsets), strict=True):
        endpoint = np.array([speed[g]**2*slopes[i:j].max(axis=0) if j > i
                             else np.zeros_like(slopes[0])
                             for g, (i, j) in enumerate(zip(a, b, strict=True))])
        numerator = endpoint[:-1]+endpoint[1:]
        if stretch:
            # Differentiating width times average twice adds 2 w' A'.
            slope = np.array([slopes[i:j].max(axis=0)
                              for i, j in zip(a[:-1], b[1:], strict=True)])
            numerator += 2*(np.diff(speed)*speed[1:])[:, None, None]*slope
        second = numerator/np.diff(edges[a])[:, None, None]
        margins.append(np.linalg.norm(second, axis=-1).max()*h*h*1e9/8)
    return error, np.array(margins), tail


def _integrate(n, k, times, mirror):
    edges, indices = np.unique(times.ravel(), return_inverse=True)
    indices = indices.reshape(times.shape)
    slopes = []
    means, bound, _ = direct(n, k, edges=edges, slope_bounds=slopes, mirror=mirror)
    area = np.cumsum(means*np.diff(edges)[None, :, None], axis=1)
    area = np.pad(area, ((0, 0), (1, 0), (0, 0)))
    readings = np.diff(area[:, indices], axis=2)/np.diff(times, axis=1)[None, :, :, None]
    reference, tail = modes()
    error = (readings-reference)*1e9
    slopes = np.array(slopes)
    return error, np.linalg.norm(bound+tail, axis=-1).max()*1e9, slopes, indices


def affine(n, k, offsets, rates, cells, mirror):
    """Independent delay and fractional rate, both common to all gates."""
    times = EDGES[None]*(1+rates[:, None])+offsets[:, None]
    values, tail, slopes, indices = _integrate(n, k, times, mirror)
    margins = []
    for ids in cells:
        low = indices[ids].min(0)
        high = indices[ids].max(0)
        width = np.diff(times[ids], axis=1).min(0)[:, None, None]
        endpoint = np.array([slopes[i:j].max(0) for i, j in zip(low, high, strict=True)])
        interior = np.array([slopes[i:j].max(0)
                             for i, j in zip(low[:-1], high[1:], strict=True)])
        bound = np.zeros_like(interior)
        for speed, step in ((np.ones_like(EDGES), np.ptp(offsets[ids])), (EDGES, np.ptp(rates[ids]))):
            # The derivative of the mean is an average of speed times slope.
            # Width times mean has a second derivative at the two edges.
            edges = speed[:, None, None]**2*endpoint
            term = 2*(np.diff(speed)*speed[1:])[:, None, None]*interior
            bound += (edges[:-1]+edges[1:]+term)/width*(step**2/8)
        margins.append(np.linalg.norm(bound, axis=-1).max()*1.e9)
    return values, np.asarray(margins), tail


def regions(n, k, y_mm, z_mm, values):
    radius = np.array([y_mm, z_mm])*.001
    lo, hi = POINT[1:]-radius, POINT[1:]+radius
    distance = min(*lo, *np.subtract(SIZE[1:], hi))
    if (not np.all(radius > 0) or distance <= 0
            or hypot(SIZE[0], distance)/SPEED[0] <= EDGES[-1]):
        raise ValueError("target region must precede side arrival")
    grid = mesh([n, k, k], list(SIZE), "bench")
    nodes = grid["node_sets"]["x+"]
    ids = np.full(len(grid["nodes_m"]), -1)
    ids[nodes] = np.arange(len(nodes))
    coords = np.asarray(grid["nodes_m"])[:, 1:]
    for face in grid["faces"]["x+"]:
        triangle = coords[face]
        bary = clip(triangle, lo, hi)
        if not len(bary):
            continue
        points = bary @ triangle
        field = np.einsum("ij,jtgd->tigd", bary, values[ids[face]])
        yield points, field


def study(n=12, k=2, delay_us=20., cells=8, y_mm=24., z_mm=4., limit=40, stretch=False):
    if (type(cells) is not int or cells <= 0 or not 0 < delay_us <= 250
            or type(limit) is not int or limit <= 0):
        raise ValueError("positive counts and delay up to 250 us required")
    offsets = np.linspace(-delay_us*1e-6 if stretch else 0., delay_us*1e-6, cells+1)
    values, margins, tail = traces(n, k, offsets, stretch)
    lower, upper, worst = np.inf, np.inf, 0.
    for points, field in regions(n, k, y_mm, z_mm, values):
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
    return dict(cells=[n, k, k], delay_us=delay_us, intervals=cells, stretch=stretch,
                half_width_mm=[y_mm, z_mm], modal_and_time_nm=float(tail),
                chord_max_nm=float(max(margins)),
                minimum_peak_nm=[float(max(0., lower-tail)), float(upper+tail)],
                maximum_peak_nm=[float(max(0., worst-tail)), float(worst+tail+max(margins))],
                witness_delay_us=float(delay*1e6), witness_yz_m=location.tolist(),
                witness_errors_nm=witness.tolist())


def replay(result):
    n, k, _ = result["cells"]
    data = request(n, k)
    speed = EDGES/EDGES[-1] if result["stretch"] else np.ones_like(EDGES)
    edges = EDGES+speed*result["witness_delay_us"]*1.e-6
    for probe in data["relative_probes"].values():
        probe["windows_s"] = np.column_stack((edges[:-1], edges[1:])).tolist()
        probe["point_m"] = [POINT[0], *result["witness_yz_m"]]
    data["source"] = "Post hoc eighth pulse with fitted point and clock"
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=12)
    parser.add_argument("--k", type=int, default=2)
    parser.add_argument("--delay-us", type=float, default=20.)
    parser.add_argument("--stretch", action="store_true",
                        help="apply ± delay at last edge by scaling every edge from zero")
    parser.add_argument("--cells", type=int, default=8)
    parser.add_argument("--y-mm", type=float, default=24.)
    parser.add_argument("--z-mm", type=float, default=4.)
    parser.add_argument("--limit", type=int, default=40)
    parser.add_argument("--emit", action="store_true")
    options = vars(parser.parse_args())
    emit = options.pop("emit")
    result = study(**options)
    print(json.dumps(replay(result) if emit else result, allow_nan=False))
