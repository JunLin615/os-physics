"""Separate axial leakage, transverse errors and face parity on the used eighth pulse."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from os_physics.mesh import solve as mesh
from os_physics.project import run
from os_physics.solid_modes import _system
from os_physics.transfer import _project
from .base_probe_wave_drag import ACCEL, DRAG, EDGES, INITIAL, POINT, SIZE, TAU, TIMES, green, request

SIGNS = np.array([[1., y, z] for y in (1, -1) for z in (1, -1)])


def transfer(square, tau):
    """Unit-participation responses for the three drives, with zero initial lag."""
    beta = DRAG/2
    if np.min(square) <= beta**2:
        raise ValueError("requires underdamped modes")
    nu = np.sqrt(square-beta**2)
    pole = -beta+1j*nu
    amp = DRAG/square+1j*(1-beta*DRAG/square)/nu
    jumps = np.diff(np.diff(ACCEL)/np.diff(TIMES), axis=1, prepend=0.)
    areas = np.zeros((3, len(EDGES), len(square)))
    for start, change in zip(TIMES[:-1], jumps.T, strict=True):
        t = np.maximum(EDGES-start, 0.)[:, None]
        memory = -tau*np.expm1(-t/tau)
        free = (np.expm1(t*pole)/pole-memory)/(1+tau*pole)
        ramp = t*t/2-(tau+DRAG/square)*(t-memory)
        areas -= change[:, None, None]*(ramp+(amp*free).real)/square
    return np.diff(areas, axis=1)/np.diff(EDGES)[None, :, None]


def transformed(data, sign):
    """Reflect the mesh through its midplanes. Leave the probe and drive fixed."""
    structure = data["structure"]
    nodes = np.array(structure["nodes_m"])
    cells = np.array(structure["tetrahedra"])
    if np.prod(sign) < 0:
        cells = cells[:, [1, 0, 2, 3]]
    nodes = np.where(sign > 0, nodes, SIZE-nodes)
    return dict(data, structure=dict(structure, nodes_m=nodes.tolist(), tetrahedra=cells.tolist()))


def study(n=12, k=2, mirror="", check=False):
    data = request(n, k)
    grid = mesh([n, k, k], list(SIZE), "bench", mirror_axes=mirror)
    data["structure"]["tetrahedra"] = grid["tetrahedra"]
    free, stiffness, mass, full, _ = _system(**data["structure"])
    square, vectors = eigh(stiffness, mass)
    phi = np.zeros((len(full), len(free)))
    phi[free] = vectors
    participation = phi.T @ full @ np.tile(np.eye(3), (len(full)//3, 1))
    points = np.where(SIGNS > 0, POINT, np.subtract(SIZE, POINT))
    ids, weights, report = _project(points, grid["nodes_m"], grid["faces"]["x+"], 1e-10)
    if len(ids) != len(points) or report["multiple_indices"]:
        raise ArithmeticError("expected unique covered probes")
    local = np.einsum("pi,pijm->pjm", weights, phi.reshape(-1, 3, len(free))[ids])
    pieces = np.empty((4, len(EDGES)-1, 3, 3))
    for i, tau in enumerate(TAU):
        pieces[:, :, i, :] = np.einsum("dgm,pm,md->pgd", transfer(square, tau),
                                       local[:, i, :], participation)
    memory = -np.diff(np.exp(-EDGES[:, None]/TAU), axis=0)*INITIAL*TAU/np.diff(EDGES)[:, None]
    total = pieces.sum(axis=-1)+memory
    reference = green(48)
    diagonal = np.diagonal(pieces, axis1=2, axis2=3)+memory-reference
    reflected = pieces*SIGNS[:, None, :, None]*SIGNS[:, None, None, :]
    maps = reflected.sum(axis=-1)+memory
    out = dict(cells=[n, k, k], mirror_axes=mirror, points_m=points.tolist(),
               by_axis_m=pieces[0].tolist(), diagonal_error_m=diagonal[0].tolist(),
               total_error_m=(total[0]-reference).tolist(),
               parity_defect_m=np.max(abs(reflected-pieces[0]), axis=0).tolist(),
               sensor_mean_error_m=(total.mean(axis=0)-reference).tolist(),
               mesh_mean_error_m=(maps.mean(axis=0)-reference).tolist())
    if check:
        direct = []
        for sign in SIGNS:
            history = run(transformed(data, sign), "base_history")["relative_probes"]
            direct.append(np.array([history[axis]["candidates"][0]["predicted_m"]
                                    for axis in "xyz"]).T)
        out["minus_history_m"] = (maps-np.array(direct)).tolist()
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=12)
    parser.add_argument("--k", type=int, default=2)
    parser.add_argument("--mirror", default="")
    parser.add_argument("--check", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
