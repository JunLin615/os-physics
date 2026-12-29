"""Compare nodal springs and integrated beds on the same tetrahedra."""
from itertools import combinations
import json

import numpy as np

from os_physics import solve
if __package__:
    from .drive_graded import graded
else:
    from drive_graded import graded


def integrated(n, hz, grade):
    data = graded(n, hz, grade)
    mesh = data["structure"]
    xyz = np.array(mesh["nodes_m"])
    spring, = data.pop("springs")
    density = spring["stiffness_N_m"]/(.03*.02)*(1+grade*(2*xyz[:, 1]/.03-1))
    data["face_springs"] = [
        dict(nodes=list(face), axis=2, stiffness_N_m3=density[list(face)].tolist())
        for cell in mesh["tetrahedra"] for face in combinations(cell, 3)
        if np.all(xyz[list(face), 0] == 0)]
    return data


if __name__ == "__main__":
    for grade in (-.9, 0, .9):
        for method in (graded, integrated):
            row = solve(method(2, [1200], grade))["samples"][0]
            print(json.dumps(dict(grade=grade, method=method.__name__,
                                  reading_urad=1e6*row["exposures"][0]["reading_rad"],
                                  imbalance_W=row["imbalance_W"])))
