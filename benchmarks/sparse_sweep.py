"""Synthetic cantilever on a vibrating base, frequencies in Hz."""
import json
import numpy as np
from os_physics import solve
from os_physics.base_response import sparse_sweep


def cantilever(shape=(24, 6, 4)):
    mesh = solve(dict(kind="mesh", frame="bench", shape=list(shape), size_m=[.12,.03,.02]))
    structure = {k: mesh[k] for k in ("frame", "nodes_m", "tetrahedra")}
    structure.update(materials=[dict(E_Pa=70e9, nu=.3, rho_kg_m3=2700)],
                     material_ids=[0]*len(mesh["tetrahedra"]),
                     fixed=[3*i+j for i in mesh["node_sets"]["x-"] for j in range(3)])
    return dict(structure=structure, source="synthetic cantilever",
                drive_Hz=[0, 1000, 1200], base_m_s2=[0, 0, 1],
                mass_per_s=2, stiffness_s=2e-6,
                observe=[mesh["node_sets"]["x+"][-1], 0])


if __name__ == "__main__":
    case = cantilever()
    r = sparse_sweep(**case)
    static = solve(dict(kind="solid", gravity_m_s2=[0,0,-1], **case["structure"]))
    ref = np.array(static["displacement_m"])[case["observe"]]
    direct = r.pop("direct")
    r["static_error_m"] = float(np.max(abs(ref - direct["relative_real_m"][0])))
    r["tip_z_real_m"] = np.array(direct["relative_real_m"])[:,0,2].tolist()
    print(json.dumps(r))
