"""Rigid stops over a strip of independent springs with a known lift-off line."""
import numpy as np
from os_physics import mesh, solve


def run(n):
    length, width, edge = .01, .004, .0037
    angle, kn = .001, 1.e11
    grid = mesh.solve([n,1,1], [length,width,.002], "bench")
    structure = {k:grid[k] for k in ("frame", "nodes_m", "tetrahedra")}
    structure.update(materials=[dict(E_Pa=1.e9, nu=.2)], material_ids=[0]*len(grid["tetrahedra"]),
                     fixed=list(range(3*len(grid["nodes_m"]))))
    patch = dict(faces=grid["faces"]["z+"], kn_Pa_m=kn, kt_Pa_m=kn, mu=0., gap_m=edge*angle)
    row = solve(dict(kind="surface_contact", structure=structure, patches=[patch],
                     steps=[dict(rotation_rad=[[0.,angle,0.]])]))["history"][0]["resultants"][0]
    # p(x) = kn * angle * max(0, x-edge); resultant acts 2/3 into the active strip.
    active = length-edge
    force = kn*angle*width*active**2/2
    moment = force*(edge+2*active/3)
    np.testing.assert_allclose([row["closed_m2"], -row["clipped_normal_N"][2],
                                row["clipped_normal_moment_Nm"][1]],
                               [width*active, force, moment], rtol=1e-12)
    return n, -row["force_N"][2]/force-1, row["moment_Nm"][1]/moment-1


if __name__ == "__main__":
    for n in (1, 2, 4, 8, 16, 32, 64):
        print(*run(n))
