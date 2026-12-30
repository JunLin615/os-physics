"""Clip the eighth-pulse probe region on tetrahedral faces and bound the minimax reading."""
import argparse
import json
from math import hypot

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import linprog

from os_physics.mesh import solve as mesh
from os_physics.solid_modes import _system
from .base_probe_wave_axes import transfer
from .base_probe_wave_drag import EDGES, INITIAL, POINT, SIZE, SPEED, TAU, modes, request


def clip(triangle, low, high):
    """Barycentric vertices of the part of a tip triangle inside a yz box."""
    poly = list(np.eye(3))
    for axis in range(2):
        for sign, boundary in ((1, low), (-1, high)):
            cut = []
            dist = sign*(triangle[:, axis]-boundary[axis])
            for j, b in enumerate(poly):
                a = poly[j-1]
                left, right = a @ dist, b @ dist
                if (left < 0 < right) or (right < 0 < left):
                    cut.append(a+(b-a)*left/(left-right))
                if right >= 0:
                    cut.append(b)
            poly = cut
    return np.array(poly).reshape(-1, 3)


def minimum(values, tolerance, limit):
    """Peak over gates at a convex combination of vertices. Inputs in nm."""
    count = len(values)
    point = np.ones(count)/count
    upper, lower = np.inf, 0.
    supports = []
    for step in range(limit):
        samples = np.einsum("v,vgi->gi", point, values)
        norms = np.linalg.norm(samples, axis=1)
        if norms.max() < upper:
            upper, witness = norms.max(), point.copy()
        if upper-lower <= tolerance:
            break
        j = norms.argmax()
        supports.append(values[:, j] @ (samples[j]/norms[j]))
        result = linprog(np.r_[np.zeros(count), 1.],
                         np.column_stack((supports, -np.ones(len(supports)))),
                         np.zeros(len(supports)), np.r_[np.ones(count), 0.][None], [1.],
                         bounds=[(0., None)]*count+[(None, None)], method="highs",
                         options={"dual_feasibility_tolerance": 1e-9,
                                  "primal_feasibility_tolerance": 1e-9})
        if not result.success:
            break
        point = np.maximum(0., result.x[:-1])
        point /= point.sum()
        dual = np.maximum(0., -result.ineqlin.marginals)
        if dual.sum() > 0:
            lower = max(lower, np.min((dual/dual.sum()) @ supports))
    return float(lower), float(upper), witness, step+1


def tip(n, k, mirror):
    grid = mesh([n, k, k], list(SIZE), "bench", mirror_axes=mirror)
    data = request(n, k)["structure"]
    data["tetrahedra"] = grid["tetrahedra"]
    free, stiffness, mass, full, _ = _system(**data)
    square, vectors = eigh(stiffness, mass)
    phi = np.zeros((len(full), len(free)))
    phi[free] = vectors
    participation = phi.T @ full @ np.tile(np.eye(3), (len(full)//3, 1))
    nodes = np.asarray(grid["node_sets"]["x+"])
    local = phi.reshape(-1, 3, len(free))[nodes]
    memory = -np.diff(np.exp(-EDGES[:, None]/TAU), axis=0)*INITIAL*TAU/np.diff(EDGES)[:, None]
    readings = np.stack([np.einsum("dgm,md,jm->jg", transfer(square, tau),
                                    participation, local[:, i], optimize=True)
                         for i, tau in enumerate(TAU)], axis=-1)+memory
    ids = np.full(len(full)//3, -1)
    ids[nodes] = np.arange(len(nodes))
    return np.asarray(grid["nodes_m"])[nodes, 1:], ids[grid["faces"]["x+"]], readings


def study(n=12, k=2, mirror="", y_mm=24., z_mm=4., tolerance_nm=.002, limit=80):
    radius = np.array([y_mm, z_mm])*.001
    lo, hi = POINT[1:]-radius, POINT[1:]+radius
    distance = min(*lo, *np.subtract(SIZE[1:], hi))
    if (not np.all(radius > 0) or distance <= 0
            or hypot(SIZE[0], distance)/SPEED[0] <= EDGES[-1]):
        raise ValueError("probe region must lie entirely before the side arrival")
    if not 0 < tolerance_nm < np.inf or type(limit) is not int or limit < 1:
        raise ValueError("positive tolerance and integer budget required")
    field, triangles, readings = tip(n, k, mirror)
    reference, tail = modes()
    margin = np.linalg.norm(tail)*1e9
    error = (readings-reference)*1e9
    lower, best, worst = np.inf, np.inf, -np.inf
    faces = 0
    for indices in triangles:
        triangle = field[indices]
        bary = clip(triangle, lo, hi)
        if not len(bary):
            continue
        faces += 1
        points = bary @ triangle
        values = np.einsum("ij,jgk->igk", bary, error[indices])
        peaks = np.linalg.norm(values, axis=2).max(axis=1)
        if peaks.max() > worst:
            worst, maximum = peaks.max(), points[peaks.argmax()]
        floor, bound, witness, _ = minimum(values, max(0., tolerance_nm-2*margin), limit)
        lower = min(lower, floor)
        if bound < best:
            best, location = bound, witness @ points
    if not faces:
        raise ArithmeticError("empty tip coverage")
    return dict(cells=[n, k, k], mirror_axes=mirror, half_width_mm=[y_mm, z_mm], faces=faces,
                minimum_peak_nm=[float(max(0., lower-margin)), float(best+margin)],
                maximum_peak_nm=[float(max(0., worst-margin)), float(worst+margin)],
                minimum_witness_yz_m=location.tolist(), maximum_witness_yz_m=maximum.tolist(),
                resolved=bool(best-lower+2*margin <= tolerance_nm))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=12)
    parser.add_argument("--k", type=int, default=2)
    parser.add_argument("--mirror", default="")
    parser.add_argument("--y-mm", type=float, default=24.)
    parser.add_argument("--z-mm", type=float, default=4.)
    parser.add_argument("--tolerance-nm", type=float, default=.002)
    parser.add_argument("--limit", type=int, default=80)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
