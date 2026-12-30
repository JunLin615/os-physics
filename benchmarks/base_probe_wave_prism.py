"""Conforming triangle × interval elements on the used axial pulse."""
import json

import numpy as np
from scipy.linalg import eigh

from os_physics.base_response import _check_count
from os_physics.mesh import solve as mesh
from os_physics.transfer import _project
from .base_probe_wave import FIFTH, echoes, filtered, request
from .base_probe_wave_space import axial


def element(h, yz):
    """Six-node right prism, lower triangle first, Cartesian DOFs per node."""
    matrix = np.column_stack((np.ones(3), yz))
    volume = abs(np.linalg.det(matrix))*h/2
    gradients = np.linalg.inv(matrix)[1:].T
    k = np.zeros((18, 18))
    m = np.zeros_like(k)
    for xi in (-1/np.sqrt(3), 1/np.sqrt(3)):
        line = np.array([1-xi, 1+xi])/2
        for triangle in (1+3*np.eye(3))/6:
            values = np.kron(line, triangle)
            dx = np.kron([-1/h, 1/h], triangle)
            grad = np.column_stack((dx, np.kron(line[:, None], gradients)))
            # At nu=0 the energy bilinear form is E times the symmetric
            # gradient contraction. Keep both shear entries in the sum.
            raw = np.einsum("ij,ab->iajb", grad, np.eye(3)).reshape(18, 3, 3)
            strain = ((raw+raw.transpose(0, 2, 1))/2).reshape(18, 9)
            k += 1920000*volume/6*(strain @ strain.T)
            m += 1200*volume/6*np.kron(np.outer(values, values), np.eye(3))
    return k, m


def study(n=12, section=2, mirror="", *, pulse=FIFTH):
    if mirror not in ("", "yz"):
        raise ValueError("use a constant triangular mesh along x")
    grid = mesh([n, section, section], [.2, .1, .1], "bench", mirror_axes=mirror)
    tip = grid["faces"]["x+"]
    nodes = np.array(grid["nodes_m"])
    k = np.zeros((nodes.size, nodes.size))
    m = np.zeros_like(k)
    for face in tip:
        ke, me = element(.2/n, nodes[face, 1:])
        for j in range(n):
            lower = np.asarray(face)-n+j
            prism = np.r_[lower, lower+1]
            ids = np.add.outer(3*prism, np.arange(3)).ravel()
            k[np.ix_(ids, ids)] += ke
            m[np.ix_(ids, ids)] += me

    free = np.repeat(nodes[:, 0] > 0, 3)
    f = -(m @ np.tile([1., 0., 0.], len(nodes)))[free]
    k, m = k[np.ix_(free, free)], m[np.ix_(free, free)]
    lift = np.zeros((nodes.size, n+1))
    lift[3*np.arange(len(nodes)), np.arange(len(nodes)) % (n+1)] = 1.
    lift = lift[free, 1:]
    weights = np.bincount(np.ravel(tip)//(n+1))/np.size(tip)
    spread = lift*np.repeat(weights, 3*n)[:, None]
    ka, ma, fa, line = axial(n, pulse)
    ratios = [np.linalg.norm(a-b)/np.linalg.norm(b) for a, b in
              ((k @ lift, spread @ ka), (m @ lift, spread @ ma), (f, spread @ fa))]
    if not max(ratios) < 1e-12:
        raise ArithmeticError("inconsistent prism restriction")

    probe = request(n, pulse=pulse)["relative_probes"]["side"]
    vertices, bary, coverage = _project([probe["point_m"]], nodes, tip, probe["tolerance_m"])
    if len(vertices) != 1 or coverage["multiple_indices"]:
        raise ArithmeticError("expected a unique face")
    read = np.zeros(nodes.size)
    read[3*vertices[0]] = bary[0]
    square, modes = eigh(k, m)
    coeff = (read[free] @ modes)*(f @ modes)
    full = filtered(np.sqrt(square), coeff, pulse)
    exact = echoes(pulse)
    result = dict(cells=[n, section, section], mirror_axes=mirror, count=len(square),
                  relative_defects=dict(zip(("stiffness", "mass", "load"), ratios)),
                  full_minus_line_m=(full-line).tolist(), full_minus_echo_m=(full-exact).tolist())
    try:
        _check_count(48, square)
    except ValueError as exc:
        result["unresolved_48"] = str(exc)
    else:
        reduced = filtered(np.sqrt(square[:48]), coeff[:48], pulse)
        result["reduced_minus_echo_m"] = (reduced-exact).tolist()
    return result


if __name__ == "__main__":
    for n, s, flip in ((6, 2, ""), (12, 2, ""), (24, 2, ""), (6, 2, "yz"), (12, 2, "yz"), (12, 4, "")):
        print(json.dumps(study(n, s, flip), allow_nan=False), flush=True)
