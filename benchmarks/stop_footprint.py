"""Fixed distributed corner traction on a reversing bar under coupled contact."""
import argparse
from itertools import product
import json
from math import factorial, prod

import numpy as np

from benchmarks.stop_hidden import setup
from benchmarks.stop_paths import reequilibrate
from os_physics import solve


def traction(nodes, faces, corner, load_N):
    """Integrate nodal hats times bilinear pressure with exact cubic moments."""
    if tuple(corner) not in product((0, 1), repeat=2):
        raise ValueError("two binary corner coordinates required")
    loads = np.zeros_like(nodes, dtype=float)
    # Normalized triangle mean lambda_i lambda_j lambda_k = prod(m!)/60.
    moments = np.array([prod(factorial(ids.count(i)) for i in range(3))/60
                        for ids in product(range(3), repeat=3)]).reshape(3, 3, 3)
    for face in faces:
        a, b, c = nodes[face]
        area = np.linalg.norm(np.cross(b-a, c-a))/2
        yz = nodes[face, 1:]/.01
        y, z = np.where(corner, yz, 1-yz).T
        loads[face, 0] += 4*load_N*(area/.01**2)*np.einsum("ijk,j,k->i", moments, y, z)
    return loads


def studies(width, layers, depth=0, load_N=.5):
    model, _ = setup(1)
    model["parts"]["bar"]["shape"] = [1, width, layers]
    model["anchors"]["right"]["stop"]["subdivisions"] = depth
    s = solve(model)["case"]["structure"]
    nodes = np.asarray(s["nodes_m"])
    for corner in product((0, 1), repeat=2):
        loads = traction(nodes, s["stops"][0]["faces"], corner, load_N)
        row = reequilibrate(s, loads)
        pieces = row.pop("pieces")
        yield dict(width=width, layers=layers, depth=depth, corner=corner,
                   force_N=float(loads[:, 0].sum()), moment_Nm=np.cross(nodes, loads).sum(axis=0).tolist(),
                   pieces=len(pieces), **row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shape", type=int, nargs=2, action="append")
    parser.add_argument("--depth", type=int, default=0)
    args = parser.parse_args()
    for width, layers in args.shape or [(1, 1), (1, 2), (2, 1), (2, 2), (4, 4)]:
        for row in studies(width, layers, args.depth):
            print(json.dumps(row, allow_nan=False))
