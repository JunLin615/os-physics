"""Split axial dispersion from section mean and local error on the used echo pulse."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from os_physics.mesh import solve as mesh
from os_physics.solid_modes import _sparse_system
from os_physics.transfer import _project
from .base_probe_wave import echoes, filtered, request, solve


def axial(n):
    """Uniform line elements, including the moving root in the inertia load."""
    h = .2/n
    mass = np.zeros((n+1, n+1))
    stiff = np.zeros_like(mass)
    for i in range(n):
        mass[i:i+2, i:i+2] += 1200*.01*h/6*np.array([[2, 1], [1, 2]])
        stiff[i:i+2, i:i+2] += 1920000*.01/h*np.array([[1, -1], [-1, 1]])
    k, m, force = stiff[1:, 1:], mass[1:, 1:], -mass[1:].sum(axis=1)
    square, modes = eigh(k, m)
    return k, m, force, filtered(np.sqrt(square), modes[-1]*(force @ modes))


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
    exact = echoes()
    row = dict(cells=[n, section, section], mirror_axes=mirror,
               line_minus_echo_m=(line-exact).tolist(), mean_minus_line_m=(area-line).tolist(),
               local_minus_mean_m=(point-area).tolist(), local_minus_echo_m=(point-exact).tolist())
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
