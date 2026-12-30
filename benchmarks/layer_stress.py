"""Two-material P2 brick under gravity with and without thermal mismatch."""
import json
from math import comb
from pathlib import Path

import numpy as np

from os_physics import mesh, solve


def case(heated):
    template = json.loads((Path(__file__).parents[1]/"examples/thermal_solid.json").read_text())
    target = dict(template["target"], shape=[2, 1, 1])
    grid = mesh.solve(**target)
    vertices = np.asarray(grid["nodes_m"])[grid["tetrahedra"]]
    ids = (vertices[:, :, 0].mean(axis=1) > .01).astype(int).tolist()
    options = dict(order=2, material_ids=ids,
                   fixed=[3*i+j for i in grid["node_sets"]["x-"] for j in range(3)],
                   materials=[dict(E_Pa=e, nu=0., rho_kg_m3=1000., alpha_per_K=a)
                              for e, a in ((7e10, 1e-5), (3.5e10, 2e-5))],
                   gravity_m_s2=[-350000., 0., 0.],
                   tractions=[[face, [7e6, 0., 0.]] for face in grid["faces"]["x+"]])
    probes = {}
    reference = []
    for i, nodes in enumerate(vertices):
        # Retain each incident material side, including all copies at x=L/2.
        for j, point in enumerate(nodes):
            probes[f"{i}-{j}"] = dict(cell=i, point_m=point.tolist())
        x = nodes[:, 0]
        low = int((x == x.min()).sum())
        # Sum of barycentric weights at the low end is Beta(low, 4-low).
        fraction = sum(comb(3, j)*.1**j*.9**(3-j) for j in range(low, 4))
        reference.append(fraction*1e-6/6)
    rise = template["rise_K"]
    return dict(kind="thermal_overlap", source=template["source"], target=target,
                capacity_J_m3K=1e6, mechanics=options, rise_K=rise if heated else [0]*len(rise),
                stress_points=probes, stress_extrema=True, peak_band_Pa=350000.), reference


def study(heated):
    model, reference = case(heated)
    result = solve(model)["mechanics"]
    cells = result["stress_extrema"]["cells"]
    volumes = {}
    for key in ("principal_max", "von_mises_max", "tensor_peak"):
        rows = [c["von_mises_max"] if key == "tensor_peak" else c for c in cells]
        volumes[key] = [r[key]["near_peak"]["volume_inner_outer_m3"] for r in rows]
    return dict(points=result["stress_points"], volumes_m3=volumes,
                analytic_volume_m3=None if heated else reference)


if __name__ == "__main__":
    print(json.dumps(dict(cold=study(False), heated=study(True)), allow_nan=False))
