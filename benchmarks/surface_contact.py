"""Independent limits in mesh spacing and sliding increments for the synthetic platen."""
import json
from pathlib import Path
import numpy as np

from os_physics import mesh, solve


def run(n, increments):
    case = json.loads((Path(__file__).parents[1]/"examples/surface_contact.json").read_text())
    grid = mesh.solve([n]*3, [.01]*3, "bench")
    left = grid["node_sets"]["x-"]
    case["structure"].update(nodes_m=grid["nodes_m"], tetrahedra=grid["tetrahedra"],
                             fixed=[3*i+j for i in left for j in range(3)],
                             material_ids=[0]*len(grid["tetrahedra"]))
    case["patches"][0]["faces"] = grid["faces"]["x+"]
    case["thermal"].update(fixed_K={str(i):320 for i in left},
                           nodal_power_W=[0.]*len(grid["nodes_m"]))
    case["steps"] = [dict(support_m=[[-2.e-6, t*6.e-6, t*8.e-6]])
                     for t in np.linspace(0., 1., increments+1)]
    # No expansion here. The second thermal pass checks the new temperature directly.
    rows = solve(dict(case, relaxation=1.))["history"]
    if not np.allclose(rows[0]["pressure_Pa"], 1.e5) or abs(sum(rows[0]["heat_out_W"])-1.) > 1e-9:
        raise ArithmeticError("uniform patch test failed")
    final = rows[-1]
    return dict(n=n, increments=increments, force_N=np.sum(final["force_N"], axis=0).tolist(),
                heat_W=sum(final["heat_out_W"]), peak_Pa=max(final["pressure_Pa"]),
                residual_N=max(r["structure"]["residual_N"] for r in rows),
                balance_W=max(abs(r["balance_W"]) for r in rows))


if __name__ == "__main__":
    for n, count in [(1,8), (2,8), (4,8), (6,8), (4,1), (4,4), (4,16)]:
        print(json.dumps(run(n, count)))
