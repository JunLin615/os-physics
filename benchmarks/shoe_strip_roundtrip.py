"""Isolate history compression using one fine rocking solution."""
import json

import numpy as np

from os_physics import mesh
from .shoe_strip_balance import stroke
from .shoe_strip_gate import _solve


def _compress(rows, grid, coarse, projection=False):
    depth, n, nz = grid["shape"]
    if type(coarse) is not int or coarse < 1 or n % coarse:
        raise ValueError("coarse count must divide fine count")
    factor = n//coarse
    if nz != n or depth % factor:
        raise ValueError("square contact mesh and compatible depth required")
    shape = [depth//factor, coarse, coarse]
    P = mesh.refinement(shape, factor)
    cells = np.array(grid["tetrahedra"])
    # Default equal-volume tetrahedra, total capacity 2 J/K.
    cap = 2.*np.bincount(cells.ravel())/cells.size
    if projection:
        project, mass = mesh.temperature_projection(shape, factor, cap)
    else:
        R, mass = mesh.restriction(shape, factor, cap)
        project = R.dot
    nodes = grid["node_sets"]["x+"]
    dims = (depth+1, n+1, n+1)
    ids = np.arange(np.prod(dims)).reshape(dims, order="F")[::factor, ::factor, ::factor]
    injection = np.searchsorted(nodes, ids[-1].ravel(order="F"))
    old = mesh.solve(shape, grid["size_m"], grid["frame"])
    trace = P[nodes][:, old["node_sets"]["x+"]]
    if not np.array_equal(np.array(rows[0]["yz_m"])[injection],
                          np.array(old["nodes_m"])[old["node_sets"]["x+"], 1:]):
        raise ValueError("unaligned contact coordinates")
    output = []
    for row in rows:
        temp = project(row["rise_K"])
        output.append(dict(row, rise_K=(P @ temp).tolist(),
                           trial_Pa=(trace @ np.array(row["trial_Pa"])[injection]).tolist(),
                           signed_Pa=(trace @ np.array(row["signed_Pa"])[injection]).tolist(),
                           coarse_defect_J=float(mass @ temp-row["energy_J"])))
    return output


def compare(coarse=1, fine=2, bins=4, level=0, fixed=False, *, projection=False):
    if type(bins) is not int or bins < 1 or type(level) is not int or level < 0:
        raise ValueError("positive bins and nonnegative level required")
    rows = stroke([.16e-6, .12e-6, .28e-6], fine, 0, rock_rad=[-2e-5, 2e-5, -2e-5],
                  durations_s=[.001]*3, entry=True, ramp=True, exchange_order=4,
                  fixed=fixed, relaxation=1. if fixed else .5, tolerance_K=1e-16)
    grid = mesh.solve([fine]*3, [.02, .01, .01], "shoe")
    original = rows[:-1]
    compressed = _compress(original, grid, coarse, projection)
    gate = _solve(grid, [original, compressed], rows[-1], bins, level, .001)
    return dict(projection=projection, min_return_K=min(compressed[-1]["rise_K"]),
                fine=fine, coarse=coarse, fixed=fixed,
                pair_exceeded=any(r["pair_exceeded"] for r in rows),
                coarse_defect_J=compressed[-1]["coarse_defect_J"], gate=gate)


if __name__ == "__main__":
    for n, k in ((4, 0), (8, 1)):
        print(json.dumps(compare(bins=n, level=k), allow_nan=False))
