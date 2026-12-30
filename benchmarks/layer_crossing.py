"""Reconstruct P2 vertex stresses across a nonmatching thermal grid."""
import json

import numpy as np

from os_physics import mesh, solve
from .layer_stress import case


def recover(grid, result, materials, heated):
    """Differentiate each incident edge from its three displacement samples."""
    x = np.array(grid["nodes_m"])
    u = np.array(result["displacement_m"])
    mid = {tuple(edge): np.array(v) for edge, v in
           zip(result["mid_edges"], result["mid_displacement_m"], strict=True)}
    out = {}
    for i, cell in enumerate(grid["tetrahedra"]):
        material = materials[int(x[cell, 0].max() > .01)]
        e, nu = material["E_Pa"], material["nu"]
        for j, a in enumerate(cell):
            rest = [b for b in cell if b != a]
            slopes = [4*mid[tuple(sorted((a, b)))]-3*u[a]-u[b] for b in rest]
            gradient = np.linalg.solve(x[rest]-x[a], slopes)
            strain = (gradient+gradient.T)/2
            rise = {0.: 10., .01: 11., .02: 12.}[x[a, 0]] if heated else 0.
            mean = np.trace(strain)/3
            dev = strain-mean*np.eye(3)
            hydro = e/(1-2*nu)*(mean-material["alpha_per_K"]*rise)
            stress = e/(1+nu)*dev+hydro*np.eye(3)
            out[f"{i}-{j}"] = stress[[0, 1, 2, 0, 1, 2], [0, 1, 2, 1, 2, 0]].tolist()
    return out


def crossing_case(n, heated):
    model, reference = case(heated)
    profile = {3: [10, 14, 8, 12], 6: [10, 12, 14, 11, 8, 10, 12]}[n]
    model["source"]["shape"] = [n, 1, 1]
    model["rise_K"] = (profile if heated else [0]*(n+1))*4
    materials = model["mechanics"]["materials"]
    if heated:
        materials[0]["nu"], materials[1]["nu"] = .23, .31
    return model, reference


def run(n, heated):
    model, reference = crossing_case(n, heated)
    materials = model["mechanics"]["materials"]
    fields = solve(model)["mechanics"]
    independent = recover(mesh.solve(**model["target"]), fields, materials, heated)
    points = fields["stress_points"]
    error = max(abs(a-b) for k, row in points.items()
                for a, b in zip(row["stress_Pa"], independent[k], strict=True))
    cells = fields["stress_extrema"]["cells"]
    bands, supported, absolute = {}, {}, {}
    for key in ("principal_max", "von_mises_max", "tensor_peak"):
        records = [c["von_mises_max"] if key == "tensor_peak" else c for c in cells]
        bands[key] = [r[key]["near_peak"]["volume_inner_outer_m3"] for r in records]
        supported[key] = [r[key]["near_peak"]["supported_inner_m3"] for r in records]
        if key != "principal_max":
            absolute[key] = [r[key]["near_peak"]["absolute_inner_m3"] for r in records]
    return dict(global_bands=fields["stress_extrema"]["global_bands"],
                absolute_m3=absolute, supported_m3=supported, points=points, recovered_Pa=independent, max_difference_Pa=error,
                bands_m3=bands, analytic_m3=None if heated else reference)


if __name__ == "__main__":
    print(json.dumps({f"{n}-{state}": run(n, state == "hot")
                      for n in (3, 6) for state in ("cold", "hot")}, allow_nan=False))
