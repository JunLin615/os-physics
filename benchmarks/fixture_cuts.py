"""Reintegrate a coupled fixture trace on independently meshed receivers."""
import argparse
import json
from math import lcm
from itertools import permutations

import numpy as np

from .fixture_curves import patch, _shape
from .fixture_flux import _brick, _tetra, L, W, D
from .fixture_hex import _responses
from .fixture_transfer import _source, _mechanical, basis, BATH, GAP


def _restrict(grid, ratio, i, j, method, side):
    """Extend one source polynomial onto the common square, including outside its half."""
    a, b = i//ratio, j//ratio
    nodal = grid[2*a:2*a+3, 2*b:2*b+3]
    x, y = [(k % ratio+np.arange(3)*.5)/ratio for k in (i, j)]
    if method == "Q2":
        return _shape(2*x-1) @ nodal @ _shape(2*y-1).T
    # Relative subcell indices select the parent P2 triangle off the diagonal.
    diff = i % ratio-j % ratio
    upper = diff < 0 or (diff == 0 and side == "upper")
    x, y = np.meshgrid(x, y, indexing="ij")
    if upper:
        x, y, nodal = y, x, nodal.T
    u, v, w = 1-x, x-y, y
    return (nodal[0, 0]*u*(2*u-1)+nodal[2, 0]*v*(2*v-1)+nodal[2, 2]*w*(2*w-1)
            +4*(nodal[1, 0]*u*v+nodal[2, 1]*v*w+nodal[1, 1]*u*w))


def quadrature(grid, source, target_plane, order):
    """Return locations in m, background areas in m² and integrated pressure in N."""
    p = (len(grid)-1)//2
    n = lcm(p, target_plane)
    h = np.array([L/(10*n), W/(2*n), 0.])
    area = h[0]*h[1]
    s, w = np.polynomial.legendre.leggauss(5)
    x, t = (a.ravel() for a in np.meshgrid((1+s)/2, (1+s)/2, indexing="ij"))
    xy = np.column_stack((x, x*t, np.zeros(len(x))))
    ref = np.vstack((xy, xy[:, [1, 0, 2]]))
    origins = np.indices((10*n, 2*n, 1)).reshape(3, -1).T
    base = ((origins[:, None]+ref)*h).reshape(-1, 3)
    weights = np.tile(x*np.kron(w, w)*area/4, 2*len(origins))
    nodes = np.indices((3, 3, 1)).reshape(3, -1).T*.5
    points, forces = [np.empty((0, 3))], [np.empty(0)]
    for i in range(n):
        for j in range(2*n):
            for side in ("lower", "upper"):
                values = _restrict(grid, n//p, i, j, source, side)
                B, dw = patch(values, order, half_face=side)
                points.append((B @ nodes+[9*n+i, j, 0])*h)
                forces.append(1e3*(B @ values.ravel()).clip(min=0)*dw*area/4)
    return base, weights, np.vstack(points), np.concatenate(forces)


def _interior_delta(source_counts, receiver_counts, method, before, after):
    """Compare both reconstructed fields at all source and receiver tetrahedral centroids."""
    error = 0.
    offsets = np.asarray(list(permutations((.25, .5, .75))))
    for counts in (source_counts, receiver_counts):
        cells = np.indices(counts).reshape(3, -1).T
        points = ((cells[:, None]+offsets)/counts*[L,W,D]).reshape(-1, 3)
        delta = basis(points, source_counts, method) @ before
        delta -= basis(points, receiver_counts, method) @ after
        error = max(error, float(np.max(abs(delta))))
    return error


def study(plane=1, layers=1, target_plane=1, target_layers=1, depth=2, order=12,
          mechanical_layers=None, mechanical_plane=None, points_m=None):
    if mechanical_plane is None:
        mechanical_plane = target_plane
    if mechanical_layers is None:
        mechanical_layers = target_layers
    if (any(type(k) is not int or k < 1 for k in
            (plane, layers, target_plane, target_layers, mechanical_plane, mechanical_layers, order)) or order < 5
            or type(depth) is not int or not 0 <= depth <= 5):
        raise ValueError("positive counts, order >= 5 and depth 0..5 required")
    counts = (10*plane, 2*plane, layers)
    receiver = (10*target_plane, 2*target_plane, target_layers)
    settings = dict(plane=plane, layers=layers, gap_nm=GAP)
    target_settings = dict(plane=mechanical_plane, layers=mechanical_layers, gap_nm=GAP)
    methods = {"P1": _tetra, "Q2": _brick}
    failures = (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError)
    for source, target in (("Q2", "P1"), ("P1", "Q2")):
        row = dict(source=source, target=target, **settings, target_plane=target_plane,
                   target_layers=target_layers, mechanical_layers=mechanical_layers,
                   mechanical_plane=mechanical_plane, depth=depth, order=order)
        try:
            trace = {}
            nodes = methods[source](counts, 3)[0]
            delta, old, watts = _source(source, counts, nodes, settings, depth, row, trace=trace)
            base, area, shoe, force = quadrature(trace["penetration_nm"], source,
                                                 target_plane, order)
            xyz, K = methods[target](receiver, 3)[:2]
            locations = np.vstack((base, shoe))
            excess = basis(locations, counts, source) @ delta+(300.-BATH)
            power = np.r_[2500.*area, .4*force]*excess
            loads = basis(locations, receiver, target).T @ power
            original = basis(old, receiver, target).T @ watts
            top = np.flatnonzero(xyz[:, 2] == D)
            temp = _responses(K, top, -loads)+.1
            replay = _responses(K, top, -original)+.1
            frozen = basis(xyz, counts, source) @ delta
            row.update(cut_W=power.sum(), cut_extra_W=power[len(base):].sum(),
                       reintegration_W=power.sum()-watts.sum(),
                       load_change_L1_W=abs(loads-original).sum(),
                       power_error_W=loads.sum()-power.sum(),
                       moment_error_Wm=((loads @ xyz-power @ locations)[:2]).tolist(),
                       balance_W=(K[top] @ temp).sum()-power.sum(),
                       max_change_K=abs(temp-replay).max())
            row["cut_roundtrip_K"] = 0.
            row["cut_interior_K"] = 0.
            solid_grid = (10*mechanical_plane, 2*mechanical_plane, mechanical_layers)
            original_temp = temp
            if solid_grid != receiver:
                sites = methods[target](solid_grid, 3)[0]
                transfer = basis(sites, receiver, target)
                recovered = basis(xyz, solid_grid, target) @ (transfer @ temp)
                row["cut_roundtrip_K"] = float(np.max(abs(recovered-temp)))
                row["cut_interior_K"] = _interior_delta(receiver, solid_grid, target, temp, transfer @ temp)
                temp = transfer @ temp
                replay = transfer @ replay
                frozen = transfer @ frozen
            for label, field in (("cut", temp), ("sample", replay), ("temperature", frozen)):
                try:
                    capture = {} if points_m is not None and label == "cut" else None
                    row[label+"_nrad"] = _mechanical(target, field, target_settings, depth, trace=capture)
                    if capture is not None:
                        from .fixture_local import compare
                        row["cut_local"] = compare(points_m, target, receiver, original_temp,
                                                   solid_grid, field, capture)
                except failures as exc:
                    row[label+"_unresolved"] = str(exc)
        except failures as exc:
            row["unresolved"] = str(exc)
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key, default in (("plane", 1), ("layers", 1), ("target-plane", 1),
                         ("target-layers", 1), ("mechanical-layers", None),
                         ("mechanical-plane", None), ("depth", 2), ("order", 12)):
        parser.add_argument("--"+key, type=int, default=default)
    parser.add_argument("--point-m", type=float, nargs=3, action="append", dest="points_m")
    for trial in study(**vars(parser.parse_args())):
        print(json.dumps(trial, allow_nan=False), flush=True)
