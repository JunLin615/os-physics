"""Separate far-patch geometry and mesh contributions to projected pointing."""
import argparse
from itertools import combinations
import json

import numpy as np

if __package__:
    from .footprint_reference import hex_system
    from .pulse_audit import RATE, continuous, project, setup, system
else:
    from footprint_reference import hex_system
    from pulse_audit import RATE, continuous, project, setup, system


def p2_map(structure, points):
    """Quadratic tetrahedral interpolation in vertex and sorted-edge order."""
    nodes = np.array(structure["nodes_m"])
    cells = np.array(structure["tetrahedra"])
    edges = sorted({tuple(sorted(edge)) for cell in cells for edge in combinations(cell, 2)})
    mids = {edge: i+len(nodes) for i, edge in enumerate(edges)}
    inverse = np.linalg.inv(np.column_stack((nodes, np.ones(len(nodes))))[cells])
    out = np.zeros((len(points), len(nodes)+len(edges)))
    for j, point in enumerate(points):
        bary = np.r_[point, 1.] @ inverse
        inside = np.flatnonzero((bary >= -1.e-11).all(axis=1))
        if not len(inside):
            raise ValueError("a patch tap lies outside the tetrahedral mesh")
        i = inside[0]
        b = bary[i]
        out[j, cells[i]] = b*(2*b-1)
        for a, c in combinations(range(4), 2):
            out[j, mids[tuple(sorted(cells[i, [a, c]]))]] = 4*b[a]*b[c]
    return out


def patches(model, cases):
    """Far length, width, x shift and y shift in mm. Near taps are fixed."""
    base = np.asarray(model["structure"]["nodes_m"])[model["observe"][:18]]
    groups = []
    for length, width, dx, dy in cases:
        if not (0 < length <= 30 and 0 < width <= 30 and
                -75 < dx <= (30-length)/2 and abs(dy) <= (30-width)/2):
            raise ValueError("keep the far footprint inside the top face and after the near center")
        taps = base.copy()
        center = np.array([.105, .015])
        taps[9:, :2] = center+(base[9:, :2]-center)*[length/30, width/30]+np.array([dx, dy])*.001
        groups.append(taps)
    return np.array(groups)


def means(mat, windows, amplitudes=(1., 1.)):
    t = np.unique(windows)
    state = continuous(mat, t, amplitudes=amplitudes)
    return np.array([(state[np.searchsorted(t, b), j-2]-state[np.searchsorted(t, a), j-2])
                     /(b-a)/RATE**2 for j, (a, b) in enumerate(windows)])


def responses(specs, grade=.9, modes=24):
    model, patterns = setup(32, 128, grade)
    coords = patches(model, specs)
    points, index = np.unique(coords.reshape(-1, 3), axis=0, return_inverse=True)
    index = index.reshape(len(specs), 18)
    exposure = model["exposure"]
    weights = np.asarray(exposure["footprints"])[:, :18]
    centers = weights @ coords
    windows = np.array(exposure["windows_s"]).reshape(2, 2)*RATE
    windows[1] += exposure["far_offset_s"]*RATE
    p = system(model, patterns, modes, weights @ p2_map(model["structure"], points)[index])
    q = hex_responses(model, specs, grade, modes, 2)
    return centers, windows, p, q


def hex_responses(model, specs, grade, modes, n, *, yz=None):
    """Evaluate the same physical taps on an independently sized Q2 grid."""
    coords = patches(model, specs)
    points, index = np.unique(coords.reshape(-1, 3), axis=0, return_inverse=True)
    index = index.reshape(len(specs), 18)
    weights = np.asarray(model["exposure"]["footprints"])[:, :18]
    k, mass, bed, load, probe = hex_system(n, points, grade, yz=yz)
    taps = weights @ probe[2*len(points):].toarray()[index]
    return project(mass, k+bed, k*model["stiffness_s"], load, taps, modes)


def compare(cases, grade=.9, modes=24):
    specs = [(30., 30., 0., 0.), *cases]
    centers, windows, p, q = responses(specs, grade, modes)
    rows = []
    for spec, pair, tet, hexa in zip(specs, centers, p, q):
        dx = pair[1, 0]-pair[0, 0]
        row = dict(length_width_dx_dy_mm=list(spec), baseline_x_m=float(dx))
        for label, mat in (("p2", tet), ("q2", hexa)):
            near, far = means(mat, windows)
            nominal = float(np.arctan2(near-far, .075))
            angle = float(np.arctan2(near-far, dx))
            reference = rows[0][label]["angle_rad"] if rows else nominal
            row[label] = dict(near_m=float(near), far_m=float(far), angle_rad=angle,
                              sampling_change_rad=nominal-reference, baseline_change_rad=angle-nominal)
        row["mesh_rad"] = row["p2"]["angle_rad"]-row["q2"]["angle_rad"]
        nominal_q2 = rows[0]["q2"]["angle_rad"] if rows else row["q2"]["angle_rad"]
        row["p2_minus_nominal_q2_rad"] = row["p2"]["angle_rad"]-nominal_q2
        rows.append(row)
    return dict(grade=grade, modes=modes, cases=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--far-mm", nargs=4, type=float, action="append", metavar=("L", "W", "DX", "DY"))
    parser.add_argument("--grade", type=float, default=.9)
    parser.add_argument("--modes", type=int, default=24)
    args = parser.parse_args()
    cases = args.far_mm or [(29, 30, 0, 0), (30, 29, 0, 0), (30, 30, -1, 0),
                            (30, 29, 0, -.5), (30, 29, 0, .5), (28, 28, 1, 0),
                            (30, 24, 0, 3)]
    print(json.dumps(compare(cases, args.grade, args.modes), allow_nan=False))
