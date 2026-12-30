"""Separate clamp reactions from recovered traction and mesh orientation."""
import json
from itertools import product

import numpy as np

from os_physics import mesh, solve
from .layer_brick import basis, rule, solution
from .layer_sections import case


def radial(y, z):
    return 2*((y/.01-.5)**2+(z/.01-.5)**2)


def corners():
    for i, j in product((0, 1), repeat=2):
        yield f"{i}{j}", dict(frame="plate", side="+", lower_m=[0, .0075*i, .0075*j],
                             upper_m=[0, .0025+.0075*i, .0025+.0075*j])


def report(y, z, residual, recovered, corner):
    return dict(corner_xx_Pa=corner, weak_N=(-residual.sum(axis=0)).tolist(),
                radial_weak_N=(-radial(y, z) @ residual).tolist(),
                recovered_N=recovered[0].tolist(), radial_recovered_N=recovered[1].tolist())


def tetra(a, axes, heated):
    model = case(a, 2, heated)
    model["target"]["mirror_axes"] = axes
    grid = mesh.solve(**model["target"])
    xyz = np.asarray(grid["nodes_m"])
    cells = np.asarray(grid["tetrahedra"])
    model["mechanics"].update(
        material_ids=(xyz[cells, 0].mean(axis=1) > .01).astype(int).tolist(),
        fixed=[3*i+k for i in grid["node_sets"]["x-"] for k in range(3)],
        tractions=[[face, [7e6, 0., 0.]] for face in grid["faces"]["x+"]])
    model["stress_sections"] = dict(corners())
    faces = {i: ids[xyz[ids, 0] == 0] for i, ids in enumerate(cells)
             if sum(xyz[ids, 0] == 0) == 3}
    model["stress_points"] = {f"{i}-{j}": dict(cell=i, point_m=xyz[j].tolist())
                              for i, ids in faces.items() for j in ids}
    solid = solve(model)["mechanics"]
    nodes = np.vstack((xyz, xyz[solid["mid_edges"]].mean(axis=1)))
    reaction = np.vstack((solid["reaction_N"], solid["mid_reaction_N"]))
    mask = nodes[:, 0] == 0
    # Degree-three Hammer rule for a quadratic weight times affine stress.
    bary = np.vstack((np.ones(3)/3, .2+.4*np.eye(3)))
    w = np.array([-27, 25, 25, 25])/48
    recovered = np.zeros((2, 3))
    for i, ids in faces.items():
        face = xyz[ids]
        area = np.linalg.norm(np.cross(face[1]-face[0], face[2]-face[0]))/2
        values = np.array([solid["stress_points"][f"{i}-{j}"]["stress_Pa"] for j in ids])
        y, z = (bary @ face[:, 1:]).T
        recovered += area*np.stack([w, w*radial(y, z)]) @ bary @ values[:, [0, 3, 5]]
    corner = {k: row["mean_stress_Pa"][0] for k, row in solid["stress_sections"].items()}
    return report(*nodes[mask, 1:].T, reaction[mask], recovered, corner)


def brick(a, t, heated):
    grids, U, residual, laws, profile, _, _, _ = solution(a, t, heated)
    law = laws[0]
    E, nu = law["E_Pa"], law["nu"]
    # The fully fixed face has zero tangential displacement derivatives.
    dx = basis(grids[0], 0, 0.)[1]
    slope = U.reshape(3, len(dx), -1).transpose(0, 2, 1) @ dx
    values = slope.T*E/(1+nu)*np.array([(1-nu)/(1-2*nu), .5, .5])
    values[:, 0] -= E/(1-2*nu)*law["alpha_per_K"]*profile[0]
    line = list(rule(grids[1], 0., .01))
    weights = sum(w*v[0] for _, w, v in line)
    radial_weights = sum(w*radial(y, .005)*v[0] for y, w, v in line)
    recovered = np.stack([np.kron(weights, weights),
                          np.kron(weights, radial_weights)+np.kron(radial_weights, weights)]) @ values
    corner = {}
    for key, spec in corners():
        vec = [sum(w*v[0] for _, w, v in rule(grid, lo, hi))/(hi-lo)
               for grid, lo, hi in zip(grids[1:], spec["lower_m"][1:], spec["upper_m"][1:])]
        corner[key] = float(np.kron(*vec) @ values[:, 0])
    axis = np.linspace(0., .01, 2*t+1)
    return report(np.repeat(axis, len(axis)), np.tile(axis, len(axis)),
                  residual[:, :len(values)].T, recovered, corner)


if __name__ == "__main__":
    for hot in (False, True):
        for a, t in ((2, 2), (4, 2), (6, 2), (6, 4), (12, 4)):
            rows = {"brick": brick(a, t, hot)}
            if t == 2:
                rows.update({axes or "original": tetra(a, axes, hot) for axes in ("", "yz", "xyz")})
            print(json.dumps(dict(shape=[a, t, t], heated=hot, rows=rows), allow_nan=False), flush=True)
