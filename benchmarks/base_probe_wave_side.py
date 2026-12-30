"""Eighth pulse near first side arrival, using signed strip averages on the tip."""
import argparse
import json
from math import hypot, sqrt

import numpy as np

from os_physics.mesh import solve as mesh
from os_physics.transfer import _project
from .base_probe_wave_direct import direct
from .base_probe_wave_drag import ACCEL, POINT, SIZE, SPEED, TAU, TIMES, request

GATES_US = np.array([[3290., 3291.], [3291.5, 3292.], [3300., 3310.], [3340., 3350.]])


def bound(radius, reference, gates=GATES_US*1.e-6):
    """Before y-side and central reference arrivals use plane strain per unit y."""
    x, y, z = POINT
    centre = SIZE[2]/2
    if not (0 < radius <= reference and radius+reference < centre-z):
        raise ValueError("disjoint strips with a wider central reference required")
    first = hypot(x, z-radius)/SPEED[0]
    limit = hypot(x, min(centre-reference, y, SIZE[1]-y))/SPEED[0]
    if gates.max() >= min(first+TIMES[1], limit):
        raise ValueError("requires isolated side and cuts inside initial ramp")
    speed = sqrt((3-1/3)*SPEED[1]**2)
    jerk = hypot(ACCEL[0, 1], ACCEL[2, 1])/TIMES[1]
    norm = sqrt(.5/radius+.5/reference)
    factor = sqrt(x*SIZE[2])*jerk*sqrt(2/speed)*norm
    age = np.maximum(gates-first, 0.)
    ceiling = factor*(np.diff(age**4.5)/np.diff(gates)).ravel()/(2.5*3.5*4.5*TAU[0])
    return first, limit, ceiling


def split_bound(radius, reference, gates=GATES_US*1.e-6):
    """Split the spatial drive at a length chosen per causal cut, never per mesh."""
    first, _, original = bound(radius, reference, gates)
    x = POINT[0]
    norm = sqrt(.5/radius+.5/reference)
    trace_speed = sqrt((3-1/3)*SPEED[1]**2)
    acceleration = ACCEL[[0, 2], 1]
    magnitude = np.linalg.norm(acceleration)
    jerk = magnitude/TIMES[1]
    effective = np.linalg.norm(acceleration*SPEED[:2])/magnitude
    # At age h use 1-exp(-x/b) and exp(-x/b), b=effective*h/4.
    # The gradient estimate gains sqrt(effective*h/(2*x)).
    factor = sqrt(x*SIZE[2])*jerk*sqrt(2/trace_speed)*norm*(effective/(2*x))**.25
    age = np.maximum(gates-first, 0.)
    split = factor*(np.diff(age**4.75)/np.diff(gates)).ravel()/(2.75*3.75*4.75*TAU[0])
    return np.minimum(original, split)


def strip(grid, centre, radius):
    """Exact mean for linear triangular interpolation, splitting at all crossed edges."""
    x, y, _ = POINT
    nodes = np.array(grid["nodes_m"])
    triangles = grid["faces"]["x+"]
    lo, hi = centre-radius, centre+radius
    cuts = {lo, hi}
    for face in triangles:
        for j, b in enumerate(face):
            a = face[j-1]
            dy = nodes[b, 1]-nodes[a, 1]
            if dy:
                t = (y-nodes[a, 1])/dy
                z = nodes[a, 2]+t*(nodes[b, 2]-nodes[a, 2])
                if 0 <= t <= 1 and lo < z < hi:
                    cuts.add(z)
    cuts = np.array(sorted(cuts))
    points = [[x, y, z] for z in .5*(cuts[1:]+cuts[:-1])]
    indices, weights, report = _project(points, nodes, triangles, 1.e-10)
    if report["uncovered_indices"]:
        raise ArithmeticError("incomplete tip strip")
    result = np.zeros(len(nodes))
    np.add.at(result, indices, weights*np.diff(cuts)[:, None]/(hi-lo))
    return result[grid["node_sets"]["x+"]]


def study(n=12, k=2, radius_mm=1., reference_mm=4., order=20):
    r, ref = radius_mm*.001, reference_mm*.001
    first, limit, ceiling = bound(r, ref)
    tightened = split_bound(r, ref)
    grid = mesh([n, k, k], list(SIZE), "bench")
    active = strip(grid, POINT[2], r)
    weights = np.array([active-strip(grid, SIZE[2]/2, width) for width in (r, ref)])
    values, errors, _ = direct(n, k, order, edges=GATES_US.ravel()*1.e-6)
    contrast = weights @ values[:, ::2, 0]
    truncation = abs(weights) @ errors[:, 0]
    floor = np.maximum(abs(contrast)-truncation[:, None]-ceiling, 0.)
    mismatch = np.maximum(abs(contrast[0]-contrast[1])-truncation.sum(), 0.)/2
    return dict(cells=[n, k, k], order=order, radius_mm=radius_mm, reference_mm=reference_mm,
                gates_us=GATES_US.tolist(), earliest_s=first, limit_s=limit,
                continuum_abs_upper_m=ceiling.tolist(), narrow_m=contrast[0].tolist(),
                broad_m=contrast[1].tolist(), time_truncation_m=truncation.tolist(),
                error_floor_m=floor.tolist(), pair_error_floor_m=mismatch.tolist(),
                split_upper_m=tightened.tolist(),
                split_floor_m=np.maximum(abs(contrast)-truncation[:, None]-tightened, 0.).tolist())


def line_request(n=12, k=2, radius_mm=1., reference_mm=4.):
    r, ref = radius_mm*.001, reference_mm*.001
    bound(r, ref)
    data = request(n, k)
    base = data["relative_probes"]["x"]
    del base["point_m"]
    probes = {}
    for name, centre, width in (("active", POINT[2], r), ("narrow", SIZE[2]/2, r),
                                ("broad", SIZE[2]/2, ref)):
        endpoints = [[*POINT[:2], centre+sign*width] for sign in (-1, 1)]
        probes[name] = dict(base, windows_s=(GATES_US*1.e-6).tolist(),
                            line_m=endpoints, normal=[1., 0., 0.])
    data["relative_probes"] = probes
    data["source"] = "Post hoc eighth pulse with axial strip observations"
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=12)
    parser.add_argument("--k", type=int, default=2)
    parser.add_argument("--order", type=int, default=20)
    parser.add_argument("--radius-mm", type=float, default=1.)
    parser.add_argument("--reference-mm", type=float, default=4.)
    parser.add_argument("--emit", action="store_true")
    options = vars(parser.parse_args())
    if options.pop("emit"):
        options.pop("order")
        output = line_request(**options)
    else:
        output = study(**options)
    print(json.dumps(output, allow_nan=False))
