"""Check the clipped P1 bath matrix against independent Gaussian slices."""
import json

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import factorized

from os_physics import solve
from os_physics.contact_heat import operator
from .free_shoe import case, reference


def compare(layers=4, steps=8):
    mesh = solve(case(layers, 1))["case"]["structure"]
    x = np.array(mesh["nodes_m"])
    faces = [f for stop in mesh["stops"] for f in stop["faces"]]
    B = operator(x, faces, 5e12*(1e-5*x[:, 1]/.01-3.7e-6), .0004)
    capacity = np.zeros(len(x))
    H = np.zeros((len(x), len(x)))
    for cell in mesh["tetrahedra"]:
        edges = x[cell[1:]]-x[cell[0]]
        volume = abs(np.linalg.det(edges))/6
        grad = np.linalg.solve(edges, np.eye(4)[1:]-np.eye(4)[0])
        H[np.ix_(cell, cell)] += 10*volume*grad.T @ grad
        capacity[cell] += 1e6*volume/4
    step = factorized((csr_matrix(H)+B+diags(capacity*steps)).tocsc())
    rise = np.full(len(x), 10.)
    for _ in range(steps):
        rise = step(capacity*steps*rise)
    exact, implicit, nodes = reference(mesh, steps)
    heat = float(capacity @ (10-rise))
    return dict(conductance_W_K=float(B.sum()), heat_J=heat, time_error_J=implicit-exact,
                integration_error_J=heat-implicit, max_error_K=float(max(abs(rise+300-nodes))))


if __name__ == "__main__":
    print(json.dumps(compare()))
