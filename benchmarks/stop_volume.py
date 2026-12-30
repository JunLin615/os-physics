"""Resolve axial ramp curvature inside mechanical elements of the synthetic bar."""
import argparse
import json

import numpy as np

from benchmarks.stop_footprint import geometry
from benchmarks.stop_gradient import replay
from benchmarks.stop_ramp import slab
from os_physics import solid


def rule(vertices, order):
    """Normalized volume weights at axial Gauss points of two-plane tetrahedra."""
    if type(order) is not int or order < 3:
        raise ValueError("need at least three Gauss points")
    z, w = np.polynomial.legendre.leggauss(order)
    u = (1+z)/2
    a = vertices.min(axis=1, keepdims=True)
    b = vertices.max(axis=1, keepdims=True)
    if np.any(a == b) or np.any((vertices != a) & (vertices != b)):
        raise ValueError("expected two distinct axial planes per cell")
    r = (vertices == b).sum(axis=1)
    density = np.array([3*(1-u)**2, 6*u*(1-u), 3*u**2])
    return a+(b-a)*u, density[r-1]*(w/2)


def projection(s, order):
    """Compile a thermal load map for the single-material P1 coupon."""
    nodes = np.asarray(s["nodes_m"])
    cells = np.asarray(s["tetrahedra"])
    points, weights = rule(nodes[cells, 0], order)
    material, = s["materials"]
    params = dict(material)
    alpha, (slope, lo, hi) = solid._expansion(params)
    operators = []
    for cell in cells:
        volume, strain, elastic, _, _ = solid._element(nodes[cell], **params)
        operators.append(volume*strain.T @ elastic)
    operators = np.asarray(operators)

    def force(delta):
        if not np.all((lo <= delta) & (delta <= hi)):
            raise ValueError("outside expansion law")
        temp = delta.reshape(points.shape)
        first = (weights*temp).sum(axis=1)
        second = (weights*temp**2).sum(axis=1)
        free = first[:, None]*alpha + .5*second[:, None]*slope
        local = np.einsum("ijk,ik->ij", operators, free)
        result = np.zeros_like(nodes, dtype=float)
        np.add.at(result, cells, local.reshape(-1, 4, 3))
        return result.ravel()

    return points.ravel(), force


def compare(axial=2, steps=8, order=8, modes=128, gap_m=440e-9, tolerance_s=1e-6):
    if any(type(n) is not int or n < 1 for n in (axial, steps)):
        raise ValueError("need positive mesh and time counts")
    s = geometry(1, 1, 0, axial)
    s["stops"][0]["gap_m"] = gap_m
    times = np.linspace(0., 10., 2*steps+1)
    cases = {}
    for name, (x, force) in (
            ("nodes", (np.asarray(s["nodes_m"])[:, 0], None)),
            ("volume", projection(s, order)),
            ("refined", projection(s, 2*order))):
        values = slab(x, times, modes)
        defect = values[1::2]-(values[:-1:2]+values[2::2])/2
        i, j = np.unravel_index(np.abs(defect).argmax(), defect.shape)
        rows = {}
        for key, stride in (("saved", 2), ("bisected", 1)):
            row = replay(s, times[::stride], values[::stride], tolerance_s,
                         thermal_force=force)
            rows[key] = row
        cases[name] = dict(rows, midpoint_minus_chord_K=float(defect[i, j]),
                           time_s=float(times[2*i+1]), x_m=float(x[j]),
                           mode_change_K=float(abs(slab(x, times, 2*modes)-values).max()))
    return dict(axial=axial, steps=steps, order=order, modes=modes, gap_m=gap_m,
                tolerance_s=tolerance_s, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--axial", type=int, default=2)
    parser.add_argument("--steps", type=int, default=8)
    parser.add_argument("--order", type=int, default=8)
    parser.add_argument("--modes", type=int, default=128)
    parser.add_argument("--gap-nm", type=float, default=440.)
    args = parser.parse_args()
    print(json.dumps(compare(args.axial, args.steps, args.order, args.modes,
                             args.gap_nm*1e-9), allow_nan=False))
