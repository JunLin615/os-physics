"""Co-located point and finite top-surface tilt on one DOP853 trajectory."""
from itertools import combinations

import numpy as np

from .fixture_transfer import SIZE


def geometry(body):
    xyz = np.asarray(body["nodes_m"])
    cells = body["tetrahedra"]
    edges = sorted({tuple(sorted(pair)) for cell in cells for pair in combinations(cell, 2)})
    return xyz, cells, edges


def pitch(body, volume):
    """Volume least-squares rotation about the centroidal y axis in nrad."""
    xyz, _, edges = geometry(body)
    nodes = np.vstack((xyz, xyz[np.asarray(edges)].mean(axis=1)))
    rotation = np.cross([0., 1., 0.], nodes-SIZE/2).ravel()
    inertia = np.prod(SIZE)*(SIZE[0]**2+SIZE[2]**2)/12
    weights = volume @ rotation
    if not np.isclose(rotation @ weights, inertia, atol=0., rtol=1.e-11):
        raise ValueError("inconsistent fixture volume inertia")
    return weights*(1.e9/inertia)


def aperture(body):
    """P2 mean difference between two top windows 4 mm by 8 mm, in nrad."""
    xyz, cells, edges = geometry(body)
    index = {edge: len(xyz)+i for i, edge in enumerate(edges)}
    weights = np.zeros((len(xyz)+len(edges), 3))
    areas = np.zeros(2)
    top = xyz[:, 2] == SIZE[2]
    for cell in cells:
        face = [i for i in cell if top[i]]
        if len(face) != 3:
            continue
        x = xyz[face, 0]
        p, q, r = xyz[face]
        area = np.linalg.norm(np.cross(q-p, r-p))/2
        for j, centre in enumerate((.004, .012)):
            if np.max(abs(x-centre)) <= .002+1.e-13:
                areas[j] += area
                for edge in combinations(face, 2):
                    weights[index[tuple(sorted(edge))], 2] += (1-2*j)*area/3
    if not np.allclose(areas, .004*SIZE[1], rtol=1.e-12, atol=0.):
        raise ValueError("incomplete top windows")
    return weights.ravel()*(1.e9/(.008*.004*SIZE[1]))


def readout(sol, probes, gate):
    """Four Gauss points integrate the degree-seven dense interpolant on each step."""
    nodes, weights = np.polynomial.legendre.leggauss(4)
    result = np.zeros(len(probes))
    if not sol.t[0] <= gate[0] < gate[1] <= sol.t[-1]:
        raise ValueError("dense trajectory must cover the exposure")
    for left, right in zip(sol.t[:-1], sol.t[1:]):
        a, b = max(left, gate[0]), min(right, gate[1])
        if b <= a:
            continue
        times = a+(b-a)/2*(1+nodes)
        motion = sol.sol(times)[:probes.shape[1]]
        result += ((probes @ motion) @ weights)*((b-a)/2)
    return result/(gate[1]-gate[0])
