"""Split axial dispersion from section mean and local error on the used echo pulse."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from os_physics.mesh import solve as mesh
from os_physics.solid_modes import _sparse_system
from os_physics.transfer import _project
from .base_probe_wave import FIFTH, echoes, filtered, request, solve


def axial(n, pulse=FIFTH):
    """Uniform line elements, including the moving root in the inertia load."""
    h = .2/n
    mass = np.zeros((n+1, n+1))
    stiff = np.zeros_like(mass)
    for i in range(n):
        mass[i:i+2, i:i+2] += 1200*.01*h/6*np.array([[2, 1], [1, 2]])
        stiff[i:i+2, i:i+2] += 1920000*.01/h*np.array([[1, -1], [-1, 1]])
    k, m, force = stiff[1:, 1:], mass[1:, 1:], -mass[1:].sum(axis=1)
    square, modes = eigh(k, m)
    return k, m, force, filtered(np.sqrt(square), modes[-1]*(force @ modes), pulse)


def prism_defects(n, section, mirror, nodes, tip, free):
    """Assemble signed inertia defects directly by counting triangular prism paths."""
    if "x" in mirror:
        raise ValueError("requires constant prism orientation along x")
    yz = np.array(nodes)[:, 1:].copy()
    for axis, name in enumerate("yz"):
        if name in mirror:
            yz[:, axis] = np.minimum(yz[:, axis], .1-yz[:, axis])
    rank = np.argsort(yz[tip].sum(axis=2), axis=1)
    corners = np.take_along_axis(np.asarray(tip), rank, axis=1)-n
    # Rows within each end follow the local transverse path. Columns are
    # the two slice values. Retain the root column until after row sums.
    pattern = 3*np.array([[9, 6], [7, 3], [4, 1], [1, 4], [3, 7], [6, 9]])
    pattern -= np.repeat([[20, 10], [10, 20]], 3, axis=0)
    integers = np.zeros((3*len(nodes), n+1), dtype=np.int64)
    for j in range(n):
        indices = 3*(np.column_stack((corners, corners+1))+j)
        np.add.at(integers[:, j:j+2], indices, pattern)
    delta = integers[free]*(2.4/(n*len(tip)*180))
    return -delta.sum(axis=1), delta[:, 1:]


def split(n, section, mirror="", check=False):
    grid = mesh([n, section, section], [.2, .1, .1], "bench", mirror_axes=mirror)
    data = request(n)
    probe = data["relative_probes"]["side"]
    nodes = grid["nodes_m"]
    cells = grid["tetrahedra"]
    data["structure"].update(nodes_m=nodes, tetrahedra=cells, material_ids=[0]*len(cells),
                             fixed=[3*i+j for i in grid["node_sets"]["x-"] for j in range(3)])
    free, k, m, mass, _ = _sparse_system(**data["structure"])
    force = -(mass @ np.tile([1., 0., 0.], len(nodes)))[free]
    # Restrict the 3D variational system to pure axial translation of each slice.
    lift = np.zeros((3*len(nodes), n+1))
    lift[3*np.arange(len(nodes)), np.rint(np.array(nodes)[:, 0]*n/.2).astype(int)] = 1.
    lift = lift[free, 1:]
    ka, ma, fa, line = axial(n)
    for small, projected in ((ka, lift.T @ (k @ lift)), (ma, lift.T @ (m @ lift)),
                             (fa, lift.T @ force)):
        if np.linalg.norm(projected-small) > 1e-12*np.linalg.norm(small):
            raise ArithmeticError("axial restriction changed")

    tip = grid["faces"]["x+"]
    # Distribute each slice resultant according to equal-area face integrals.
    # Along x the generated node indices run fastest, with n+1 nodes per row.
    tip_ids = np.asarray(tip).ravel()
    trace = np.bincount(tip_ids//(n+1), minlength=(section+1)**2)/len(tip_ids)
    spread = lift*trace[(free//3)//(n+1), None]
    if (np.linalg.norm(k @ lift-spread @ ka) > 1e-12*np.linalg.norm(ka)
            or not np.allclose(lift.T @ spread, np.eye(n), rtol=1e-12, atol=0.)):
        raise ArithmeticError("slice traction does not reproduce axial stiffness")
    load_defect = force-spread @ fa
    mass_defect = m @ lift-spread @ ma
    expected_load, expected_mass = prism_defects(n, section, mirror, nodes, tip, free)
    if (np.linalg.norm(load_defect-expected_load) > 1e-12
            or np.linalg.norm(mass_defect-expected_mass) > 1e-12):
        raise ArithmeticError("prism inertia mismatch")
    interior = np.asarray(nodes)[free//3, 0] < .2
    vertices, weights, report = _project([probe["point_m"]], nodes, tip, probe["tolerance_m"])
    if len(vertices) != 1 or report["multiple_indices"]:
        raise ArithmeticError("need unique tip projection")
    square, modes = eigh(k.toarray(), m.toarray())
    tip_x = np.zeros((len(nodes), len(square)))
    tip_x[free[free % 3 == 0]//3] = modes[free % 3 == 0]
    # Every triangle has equal area on this grid.
    mean = tip_x[tip].mean(axis=(0, 1))
    local = weights[0] @ tip_x[vertices[0]]
    part = force @ modes
    area = filtered(np.sqrt(square), part*mean)
    point = filtered(np.sqrt(square), part*local)
    # Same sensor initialization. Subtract pairs of complete responses so
    # the homogeneous lag term cancels once in each residual contribution.
    matched = filtered(np.sqrt(square), ((spread @ fa) @ modes)*local)
    exact = echoes()
    row = dict(cells=[n, section, section], mirror_axes=mirror,
               line_minus_echo_m=(line-exact).tolist(), mean_minus_line_m=(area-line).tolist(),
               local_minus_mean_m=(point-area).tolist(), local_minus_echo_m=(point-exact).tolist())
    row["inertia"] = dict(load_defect_norm_kg=float(np.linalg.norm(load_defect)),
                          interior_load_norm_kg=float(np.linalg.norm(load_defect[interior])),
                          mass_defect_frobenius_kg=float(np.linalg.norm(mass_defect)),
                          load_m=(point-matched).tolist(), relative_mass_m=(matched-line).tolist())
    if check:
        if section != 2 or mirror:
            raise ValueError("CLI case uses the standard 2 by 2 section")
        row["series_minus_history_m"] = (point-solve(n, False)).tolist()
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="also run base_history on standard grids")
    args = parser.parse_args()
    for n, s, flip in ((6, 2, ""), (12, 2, ""), (24, 2, ""), (12, 1, ""),
                       (12, 2, "yz"), (12, 3, ""), (12, 4, ""), (12, 4, "yz")):
        row = split(n, s, flip, args.check and s == 2 and not flip)
        print(json.dumps(row, allow_nan=False), flush=True)
